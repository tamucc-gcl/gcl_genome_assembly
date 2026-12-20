// Separate full-read experiment. Retain the expensive alignment across reporting iterations.
nextflow.enable.dsl=2

params.org_reads = null
params.org_source = null

process BRIDGE_ALIGNMENT {
    cpus 16
    memory '32 GB'
    time '16h'
    stageInMode 'symlink'
    conda 'bioconda::graphaligner=1.0.20 conda-forge::python=3.11'
    errorStrategy 'terminate'
    input:
    path reads, stageAs:'all.fastq.gz'
    path plastid
    path mitochondrial
    path helper
    output:
    path 'reads.gaf.gz', emit: gaf
    path 'align.log', emit: log
    script:
    """
    set -euo pipefail
    python3 $helper prepare
    GraphAligner -g combined.gfa -f all.fastq.gz -x dbg -t ${task.cpus} -a reads.gaf > align.log 2>&1 || {
        tail -40 align.log >&2
        exit 1
    }
    tail -10 align.log
    gzip -1 reads.gaf
    """
}

process BRIDGE_COUNTS {
    cpus 2
    memory '32 GB'
    time '10h'
    conda 'conda-forge::python=3.11'
    errorStrategy 'terminate'
    input:
    path gaf
    path log
    path sampling
    path plastid
    path mitochondrial
    path scripts
    output:
    path 'support', emit: data
    path 'supporting_reads.tsv.gz', emit: reads
    script:
    """
    python3 -B count_bridges.py
    """
}

process BRIDGE_TABLES {
    cpus 1
    memory '8 GB'
    time '1h'
    conda 'conda-forge::python=3.11'
    input:
    path support
    path plastid
    path mitochondrial
    path scripts
    output:
    path 'review'
    script:
    """
    python3 -B review_bridges.py
    """
}

process BRIDGE_FIGURES {
    cpus 2
    memory '8 GB'
    time '1h'
    conda 'conda-forge::r-base=4.4 conda-forge::r-ggplot2=3.5.2 conda-forge::r-patchwork=1.3.0 conda-forge::r-igraph conda-forge::r-ragg conda-forge::fonts-conda-ecosystem'
    publishDir "${params.outdir}",mode:'copy'
    input:
    path review
    path script_file
    output:
    path 'support'
    script:
    """
    set -euo pipefail
    mkdir support
    cp review/* support/
    Rscript $script_file support
    """
}

workflow {
    if(!params.org_source || !params.org_reads) error 'Supply the original GetOrganelle output and full ONT FASTQ.gz'
    def plastid=file("${params.org_source}/go_embplant_pt",checkIfExists:true)
    def mito=file("${params.org_source}/go_embplant_mt",checkIfExists:true)
    def stats=file("${params.org_source}/sampling.json",checkIfExists:true)
    def core=file("${projectDir}/organelle_bridges.py",checkIfExists:true)
    BRIDGE_ALIGNMENT(file(params.org_reads,checkIfExists:true),plastid,mito,core)
    BRIDGE_COUNTS(BRIDGE_ALIGNMENT.out.gaf,BRIDGE_ALIGNMENT.out.log,stats,plastid,mito,
        [core,file("${projectDir}/count_bridges.py",checkIfExists:true)])
    BRIDGE_TABLES(BRIDGE_COUNTS.out.data,plastid,mito,
        [core,file("${projectDir}/review_bridges.py",checkIfExists:true)])
    BRIDGE_FIGURES(BRIDGE_TABLES.out,file("${projectDir}/plot_bridges.R",checkIfExists:true))
}
