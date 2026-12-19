// Independent, single-sample plant pilot. No production assembly or filtering.
nextflow.enable.dsl=2
include { parseSampleSheet } from '../../functions/input_validation.nf'
include { getorganelleCoverageFor; getorganelleKmersFor; getorganelleRecursionFor } from '../../functions/taxonomy.nf'
include { DOWNLOAD_GETORGANELLE_DB } from '../../modules/download_getorganelle_db.nf'
include { TRIM_SHORTREAD } from '../../modules/trim_shortread.nf'

params.org_train = 1000
params.org_holdout = 100
params.org_genome_bp = null

process PARTITION_ONT {
    cpus 2
    memory '4 GB'
    time '8h'
    conda 'conda-forge::python=3.11'
    publishDir "${params.outdir}/organelle", pattern:'sampling.json', mode:'copy'
    input:
    path reads
    path script_file
    output:
    path 'correction.fq.gz', emit: training
    path 'validation.fq.gz', emit: validation
    path 'sampling.json', emit: stats
    script:
    """
    python3 $script_file '$reads' ${params.org_train as int} ${params.org_holdout as int}
    """
}

process CORRECT_ONT {
    cpus 24
    memory '120 GB'
    time '36h'
    conda 'bioconda::canu=2.3'
    publishDir "${params.outdir}/organelle", pattern:'canu.*', mode:'copy'
    input:
    path reads
    val size
    output:
    path 'corrected.fasta.gz', emit: corrected
    path 'canu.log'
    path 'canu.version'
    script:
    """
    set -euo pipefail
    canu -version > canu.version 2>&1
    canu -correct -p ONT -d correction useGrid=false genomeSize=$size maxThreads=${task.cpus} maxMemory=100 \\
        -nanopore $reads > canu.log 2>&1 || { tail -60 canu.log >&2; exit 1; }
    cp correction/ONT.correctedReads.fasta.gz corrected.fasta.gz
    test -s corrected.fasta.gz
    """
}

process FETCH_PMAT {
    cpus 1
    memory '2 GB'
    time '30m'
    conda 'conda-forge::curl'
    output:
    path 'PMAT2-2.2.0'
    script:
    '''
    set -euo pipefail
    curl -fLsS --retry 3 https://codeload.github.com/aiPGAB/PMAT2/tar.gz/refs/tags/v2.2.0 -o pmat.tar.gz
    echo "f1426c6c4a3d94b95b7e88649a08b19d73c01cc672845430f54ed6df42a61348  pmat.tar.gz" | sha256sum -c -
    tar xzf pmat.tar.gz
    test -x PMAT2-2.2.0/PMAT
    test -x PMAT2-2.2.0/bin/runAssembly
    '''
}

process ASSEMBLE_PMAT {
    cpus 16
    memory '96 GB'
    time '24h'
    conda 'bioconda::blast=2.16.0'
    publishDir "${params.outdir}/organelle", mode:'copy'
    input:
    path corrected
    path tools
    val size
    output:
    path 'pmat'
    script:
    // In 2.2.0 plant mode, 'mt' runs the plastid pass first and then mitochondria.
    """
    set -euo pipefail
    mkdir pmat
    blastn -version > pmat/blast.version
    bp=\$(gzip -dc $corrected | awk '!/^>/{n+=length} END{printf "%.0f",n}')
    test "\$bp" -gt 0
    factor=\$(awk -v n="\$bp" -v g=$size 'BEGIN{print (n>2*g ? 2*g/n : 1)}' )
    printf 'corrected_bp\\tfactor\\tgenome_bp\\n%s\\t%s\\t%s\\n' "\$bp" "\$factor" '$size' > pmat/input.tsv
    ./${tools}/PMAT autoMito -i $corrected -o native -t ont -p 0 -G mt -x 0 -g $size -T ${task.cpus} -D 42 -F "\$factor" \\
        > pmat/run.log 2>&1 || { tail -60 pmat/run.log >&2; exit 1; }
    grep -q 'Task over' pmat/run.log || { tail -35 pmat/run.log >&2; exit 1; }
    test -s native/assembly_result/PMATAllContigs.fna
    test -s native/assembly_result/PMATContigGraph.txt
    cp -r native/gfa_result pmat/
    cp native/assembly_result/{PMATAllContigs.fna,PMATContigGraph.txt} pmat/
    for f in native/PMAT.log native/PMAT_orgAss.txt; do if [[ -s "\$f" ]]; then cp "\$f" pmat/; fi; done
    """
}

process ASSEMBLE_ILLUMINA {
    tag "${org}"
    label 'getorganelle'
    errorStrategy 'finish'
    publishDir "${params.outdir}/organelle", mode:'copy'
    input:
    tuple val(org),path(r1),path(r2),val(cov),val(rounds),val(kmers)
    val database
    path wrapper
    output:
    path "go_${org}"
    script:
    // Keep every path and graph from the reads run, without pruning low-depth branches.
    """
    set -euo pipefail
    mkdir go_${org}
    python3 $wrapper --log go_${org}/run.log -- get_organelle_from_reads.py \\
        --config-dir '$database' -1 $r1 -2 $r2 -F $org --phred-offset 33 --reduce-reads-for-coverage $cov \\
        -R $rounds -k $kmers -o native -t ${task.cpus}
    shopt -s nullglob
    for f in native/*.path_sequence.fasta native/*.gfa native/*.fastg native/get_org.log.txt native/extended_spades/assembly_graph.fastg native/extended_spades/assembly_graph_with_scaffolds.gfa; do
        if [[ -s "\$f" ]]; then cp "\$f" go_${org}/; fi
    done
    get_organelle_from_reads.py --version > go_${org}/version.txt 2>&1
    """
}

process EVALUATE_ORGANELLES {
    cpus 8
    memory '16 GB'
    time '8h'
    conda 'conda-forge::python=3.11 bioconda::minimap2=2.31'
    publishDir "${params.outdir}/organelle", mode:'copy'
    input:
    path results
    path validation
    path stats
    path evaluator
    val sample
    output:
    path 'review'
    script:
    """
    python3 $evaluator '$sample' ${task.cpus}
    """
}

workflow {
    def parsed = parseSampleSheet(params.sample_sheet)
    if(parsed.samples.size()!=1 || parsed.status.size()!=1) error 'Supply one ONT sample with paired shotgun reads'
    def (meta,reads) = parsed.samples.first()
    if(!meta.ont || !meta.shortread) error 'Both ONT and matched shotgun reads are needed'
    if(!params.org_genome_bp || !(params.org_genome_bp.toString()==~ /[1-9][0-9]*/)) error 'Set --org_genome_bp to the estimated haploid length'
    def size = params.org_genome_bp.toString()
    def db = file("${params.outdir}/getorganelle_db").toString()
    DOWNLOAD_GETORGANELLE_DB(Channel.value(db),false)
    TRIM_SHORTREAD(Channel.of(tuple(meta,reads.sr_r1,reads.sr_r2)))
    jobs = TRIM_SHORTREAD.out.trimmed_reads.flatMap { m,r1,r2 ->
        ['embplant_mt','embplant_pt'].collect { org ->
            tuple(org,r1,r2,getorganelleCoverageFor(org),getorganelleRecursionFor(org),getorganelleKmersFor(org))
        }
    }
    ASSEMBLE_ILLUMINA(jobs,DOWNLOAD_GETORGANELLE_DB.out.config_dir,
        file("${projectDir}/../../py_scripts/organelle_command.py",checkIfExists:true))
    PARTITION_ONT(reads.ont_fastq,file("${projectDir}/partition_ont.py",checkIfExists:true))
    CORRECT_ONT(PARTITION_ONT.out.training,size)
    FETCH_PMAT()
    ASSEMBLE_PMAT(CORRECT_ONT.out.corrected,FETCH_PMAT.out,size)
    EVALUATE_ORGANELLES(ASSEMBLE_ILLUMINA.out.mix(ASSEMBLE_PMAT.out).toList(),
        PARTITION_ONT.out.validation,PARTITION_ONT.out.stats,
        file("${projectDir}/evaluate_organelles.py",checkIfExists:true),meta.sample)
}
