// Plant ONT organelle recovery. Each sample has independent read partitions and graph decisions.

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

process PLANT_FETCH_PMGA {
    cpus 1
    memory '4 GB'
    time '6h'
    scratch false
    output:
    path 'PMGA_tools'
    script:
    """
    set -euo pipefail
    curl -fsSL --retry 4 -o PMGA.tar.gz https://ndownloader.figshare.com/files/49723380
    echo 'f2af896bbd51d43d648c48024acae2ee  PMGA.tar.gz' | md5sum -c -
    tar -xzf PMGA.tar.gz --no-same-owner
    # Restore owner access to read-only container directories so the work tree can be removed.
    find -P PMGA_tools -xdev -type d ! -perm -0700 -exec chmod u+rwx -- {} ';'
    mkdir -p PMGA_tools/{mnt,dev,proc,tmp}
    test -x PMGA_tools/usr/local/bin/mgavas_m
    rm PMGA.tar.gz
    """
}

process PLANT_FETCH_PGA {
    cpus 1
    memory '1 GB'
    time '20m'
    input:
    val accession
    output:
    tuple val(accession),path('pga_assets')
    script:
    """
    set -euo pipefail
    mkdir -p pga_assets/reference
    cd pga_assets
    curl -fsSL --retry 4 -o PGA_v2.pl 'https://raw.githubusercontent.com/quxiaojian/PGA2/858d9b71233547c9f289c441c38988599524563d/PGA_v2.pl'
    echo '7e164c451bfbda2429e581c32e27ee8d832c43e041081bddc165beba2ea7d22f  PGA_v2.pl' | sha256sum -c -
    curl -fsSL --retry 4 -o reference/reference.gb 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${accession}&rettype=gbwithparts&retmode=text'
    awk -v acc='${accession}' '\$1=="VERSION" && \$2==acc {ok=1} END {exit !ok}' reference/reference.gb
    grep -q '^     CDS ' reference/reference.gb
    sha256sum reference/reference.gb PGA_v2.pl > sources.sha256
    """
}

process PARTITION_ONT {
    tag "$id"
    cpus 2
    memory '4 GB'
    time '16h'
    conda 'conda-forge::python=3.11'
    publishDir "${params.outdir}/organelle/${id}/evidence", pattern:'sampling.json', mode:'copy'
    input:
    tuple val(id), path(reads)
    path script_file
    output:
    tuple val(id), path('pmat.ids.gz'), emit: selection
    tuple val(id), path('validation.fq.gz'), path('sampling.json'), emit: validation
    script:
    """
    python3 $script_file '$reads' ${params.pmat_correction_per_10000 as int} ${params.pmat_validation_per_10000 as int}
    """
}

process SELECT_CORRECTED {
    tag "$id"
    cpus 4
    memory '12 GB'
    time '16h'
    stageInMode 'symlink'
    conda 'conda-forge::python=3.11 conda-forge::pigz=2.8'
    errorStrategy 'terminate'
    publishDir "${params.outdir}/organelle/${id}/evidence", pattern:'export.json', mode:'copy'
    input:
    tuple val(id), path(corrected), path(ids)
    path converter
    output:
    tuple val(id), path('corrected.fasta.gz'), emit: fasta
    path 'export.json'
    script:
    """
    set -euo pipefail
    pigz -dc -p 2 '$corrected' | python3 $converter '$ids'
    """
}

process ASSEMBLE_PMAT {
    tag "$id"
    cpus 16
    memory '96 GB'
    time '24h'
    conda 'bioconda::blast=2.16.0'
    publishDir "${params.outdir}/organelle/${id}/evidence", mode:'copy'
    input:
    tuple val(id), path(corrected), val(size)
    path tools
    output:
    tuple val(id), path('pmat')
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
    mkdir -p pmat/gfa_result
    if [[ -d native/gfa_result ]]; then cp -r native/gfa_result/. pmat/gfa_result/; fi
    cp native/assembly_result/{PMATAllContigs.fna,PMATContigGraph.txt} pmat/
    for f in native/PMAT.log native/PMAT_orgAss.txt; do if [[ -s "\$f" ]]; then cp "\$f" pmat/; fi; done
    """
}

process PLANT_RECONSTRUCT {
    tag "$id"
    cpus 1
    memory '2 GB'
    time '20m'
    conda 'conda-forge::python=3.11'
    errorStrategy 'terminate'
    publishDir "${params.outdir}/organelle/${id}/evidence",mode:'copy'
    input:
    tuple val(id), path('gfa_result')
    path helper
    output:
    tuple val(id), path('paths')
    script:
    """
    python3 $helper prepare
    """
}

process PLANT_CHECK_READS {
    tag "$id"
    cpus 8
    memory '12 GB'
    time '4h'
    conda 'conda-forge::python=3.11 bioconda::minimap2=2.31'
    publishDir "${params.outdir}/organelle/${id}/evidence",mode:'copy'
    input:
    tuple val(id), path(paths), path(reads), path(sampling)
    path helper
    output:
    tuple val(id), path('validation')
    script:
    """
    python3 $helper validate --threads ${task.cpus}
    """
}

process PLANT_COMPARE_ILLUMINA {
    tag "$id"
    cpus 4
    memory '4 GB'
    time '1h'
    conda 'conda-forge::python=3.11 bioconda::minimap2=2.31'
    publishDir "${params.outdir}/organelle/${id}/evidence",mode:'copy'
    input:
    tuple val(id), path(validation), path('graphs/*')
    path helper
    output:
    tuple val(id), path('comparison')
    script:
    """
    python3 $helper compare --threads ${task.cpus}
    """
}

process PLANT_PGA {
    tag "$id"
    cpus 2
    memory '8 GB'
    time '2h'
    conda 'conda-forge::perl=5.32.1 bioconda::blast=2.16.0'
    publishDir "${params.outdir}/organelle/${id}/native",mode:'copy'
    input:
    tuple val(id), path(validation), path(assets)
    output:
    tuple val(id), path('pga')
    script:
    """
    set -euo pipefail
    mkdir target pga
    if [[ ! -s validation/pt.fa ]]; then touch pga/unresolved; exit 0; fi
    cp validation/pt.fa target/plastome.fasta
    # PGA2 strips the reference basename from its path, including matching directory names.
    mkdir refs
    cp $assets/reference/reference.gb refs/seed.gb
    cp $assets/sources.sha256 pga/
    # PGA2 can put a dollar sign in filenames passed unquoted to the shell.
    # One target per isolated task allows a fixed stem in a private script copy.
    awk '
        \$1=="my" && \$2=="\$random" && \$3=="=" { print "my \$random = q(pga_tmp);"; n++; next }
        { print }
        END { if (n!=1) { print "Unexpected PGA2 temporary filename declaration" > "/dev/stderr"; exit 1 } }
    ' $assets/PGA_v2.pl > PGA_task.pl
    sha256sum PGA_task.pl >> pga/sources.sha256
    perl PGA_task.pl -r refs -t target -o gb -f circular -w warning > pga/run.log 2>&1 || { tail -40 pga/run.log >&2; exit 1; }
    # PGA2 can exit successfully even when one of the underlying searches fails.
    if grep -Ei 'command line argument error|BLAST (database )?error|file is not accessible|closed filehandle|command not found|cannot exec|can.t exec' pga/run.log >&2; then
        exit 1
    fi
    test -s gb/plastome.gb || { tail -40 pga/run.log >&2; exit 1; }
    grep -q '^     CDS ' gb/plastome.gb || { tail -40 pga/run.log >&2; exit 1; }
    cp gb/* pga/
    blastn -version > pga/blast.version
    """
}

process PLANT_PMGA {
    tag "$id"
    cpus 12
    memory '48 GB'
    time '12h'
    errorStrategy 'terminate'
    scratch false
    stageInMode 'symlink'
    publishDir "${params.outdir}/organelle/${id}/native",mode:'copy',pattern:'pmga_native'
    input:
    tuple val(id), path(validation)
    path image
    output:
    tuple val(id), path('pmga_native'), emit:raw
    script:
    """
    set -euo pipefail
    if [[ ! -s validation/mt.fa ]]; then mkdir pmga_native; touch pmga_native/unresolved; exit 0; fi
    engine=\$(command -v singularity || command -v apptainer) || { echo 'Missing Singularity or Apptainer' >&2; exit 1; }
    mkdir -p pmga/output
    cp validation/mt.fa pmga/mito.fasta
    "\$engine" --version > pmga/engine.version
    "\$engine" exec --cleanenv --contain --bind "\$PWD/pmga:/mnt" --pwd /mnt "\$(realpath $image)" \\
      /usr/local/bin/mgavas_m -pid plantmt --in /mnt/mito.fasta --db 1 --outdir /mnt/output > pmga/run.log 2>&1 || { tail -50 pmga/run.log >&2; exit 1; }
    find pmga/output -type f -printf '%P\\t%s\\n' > pmga/inventory.tsv
    test -s pmga/output/plantmt.gbf || { tail -50 pmga/run.log >&2; exit 1; }
    mkdir pmga_native
    cp pmga/output/plantmt.gbf pmga/output/plantmt.gff pmga/{engine.version,inventory.tsv,run.log} pmga_native/
    for f in pmga/output/results/{errorsummary.val,plantmt.maker.val}; do
        if [[ -f "\$f" ]]; then cp "\$f" pmga_native/; fi
    done
    tail -10 pmga/run.log
    """
}

process PLANT_ANNOTATION_MAP {
    tag "$sample:$kind"
    cpus 1
    memory '6 GB'
    time '1h'
    conda 'conda-forge::python=3.11 conda-forge::biopython conda-forge::pycirclize=1.10.1'
    publishDir "${params.outdir}/organelle/${sample}",mode:'copy'
    input:
    tuple val(sample), val(kind), path(annotated), path(validation), val(species)
    path helper
    path plot
    output:
    tuple val(sample), path("{mitogenome,plastome}",arity:'1')
    script:
    def title=kind=='pt' ? 'plastome' : 'mitogenome'
    """
    set -euo pipefail
    if [[ -e $annotated/unresolved ]]; then mkdir $title; touch $title/unresolved; exit 0; fi
    export MPLBACKEND=Agg MPLCONFIGDIR="\$PWD/.mpl"
    python3 $helper normalize --sample '$sample' --tag '$kind' --species '$species'
    test -s $title/${sample}_${title}.gb
    python3 $plot --genbank $title/${sample}_${title}.gb --sample_id $sample --organelle $title \\
      --output $title/${sample}_${title}_circular.png --dpi 300 --width 12
    """
}

process PLANT_SUMMARY {
    tag "$sample"
    cpus 1
    memory '2 GB'
    time '20m'
    conda 'conda-forge::python=3.11 conda-forge::biopython'
    publishDir "${params.outdir}/organelle/${sample}",mode:'copy'
    input:
    tuple val(sample), path(products), path(validation), path(comparison), val(species), val(ref), val(compare)
    path helper
    output:
    tuple val(sample), path('report.md'), path('summary.tsv'), emit: report
    path 'versions.tsv', emit: versions
    script:
    """
    python3 $helper report --sample $sample --species '$species' --reference $ref ${compare ? '--compare' : ''}
    """
}
