// Two independent plant pilots. Run one entry point per comparison directory.
nextflow.enable.dsl=2
include { FETCH_PMAT; ASSEMBLE_PMAT } from './organelle_pilot.nf'

params.org_source = null
params.org_reads = null
params.org_validation = null

process EXPORT_CORRECTED {
    cpus 24
    memory '120 GB'
    time '24h'
    conda 'bioconda::hifiasm=0.25.0 conda-forge::python=3.11'
    errorStrategy 'terminate'
    publishDir "${params.outdir}", pattern:'*.{log,json}', mode:'copy'
    input:
    path reads, stageAs:'subset.fastq.gz'
    path converter
    output:
    path 'corrected.fasta.gz', emit: fasta
    path 'hifiasm.log'
    path 'export.json'
    script:
    """
    set -euo pipefail
    hifiasm --ont --primary --write-ec -t ${task.cpus} -o native subset.fastq.gz 2> hifiasm.log || {
        tail -40 hifiasm.log >&2
        exit 1
    }
    test -s native.ec.fq
    python3 $converter native.ec.fq
    """
}

process GRAPH_SUPPORT {
    cpus 12
    memory '32 GB'
    time '12h'
    conda 'bioconda::graphaligner=1.0.20 conda-forge::python=3.11'
    errorStrategy 'terminate'
    publishDir "${params.outdir}", pattern:'support', mode:'copy'
    input:
    path reads, stageAs:'validation.fq.gz'
    path plastid
    path mitochondrion
    path sampling
    path script_file
    output:
    path 'support'
    path 'supporting_reads.tsv.gz', emit: ids
    script:
    """
    set -euo pipefail
    python3 $script_file prepare
    GraphAligner -g combined.gfa -f validation.fq.gz -x dbg -t ${task.cpus} -a reads.gaf > align.log 2>&1 || {
        tail -40 align.log >&2
        exit 1
    }
    python3 $script_file summarize
    cp align.log sampling.json support/
    """
}

process CHECK_PMAT {
    cpus 8
    memory '12 GB'
    time '4h'
    conda 'conda-forge::python=3.11 bioconda::minimap2=2.31'
    publishDir "${params.outdir}", mode:'copy'
    input:
    path pmat
    path plastid
    path mitochondrion
    path validation, stageAs:'validation.fq.gz'
    path scripts
    output:
    path 'comparison'
    script:
    """
    python3 -B compare_pmat.py ${task.cpus}
    """
}

workflow BRIDGES {
    if(!params.org_source || !params.org_reads) error 'Supply previous GetOrganelle directory and reserved ONT reads'
    GRAPH_SUPPORT(file(params.org_reads,checkIfExists:true),
        file("${params.org_source}/go_embplant_pt",checkIfExists:true),
        file("${params.org_source}/go_embplant_mt",checkIfExists:true),
        file("${params.org_source}/sampling.json",checkIfExists:true),
        file("${projectDir}/organelle_bridges.py",checkIfExists:true))
}

workflow REUSE_EC {
    if(!params.org_reads || !(params.org_genome_bp?.toString()==~ /[1-9][0-9]*/))
        error 'Supply a small ONT partition and haploid genome size'
    if(!params.org_source || !params.org_validation) error 'Supply GetOrganelle output and reserved validation reads'
    def validation = file(params.org_validation,checkIfExists:true)
    if(validation.toRealPath()==file(params.org_reads,checkIfExists:true).toRealPath()) error 'Training and validation files must differ'
    FETCH_PMAT()
    EXPORT_CORRECTED(file(params.org_reads,checkIfExists:true),
        file("${projectDir}/export_ont.py",checkIfExists:true))
    ASSEMBLE_PMAT(EXPORT_CORRECTED.out.fasta,FETCH_PMAT.out,params.org_genome_bp.toString())
    CHECK_PMAT(ASSEMBLE_PMAT.out,
        file("${params.org_source}/go_embplant_pt",checkIfExists:true),
        file("${params.org_source}/go_embplant_mt",checkIfExists:true), validation,
        ['compare_pmat','evaluate_organelles'].collect { file("${projectDir}/${it}.py",checkIfExists:true) })
}
