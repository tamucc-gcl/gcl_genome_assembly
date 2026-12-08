nextflow.enable.dsl=2

process SWAVE_REPORTING {
    cpus 1
    memory '4 GB'
    time '90m'
    scratch false
    stageInMode 'symlink'
    publishDir params.outdir, mode:'copy', overwrite:true
    conda 'conda-forge::python=3.11 conda-forge::r-base=4.3.3 conda-forge::r-ggplot2=3.5.2 conda-forge::r-readr=2.1.5'
    input:
    path evidence
    path prepared
    path summary
    path plotter
    output:
    path 'report'
    script:
    """
    python3 '${summary}' --source '${evidence}' --prepared '${prepared}' --out report
    Rscript '${plotter}' report
    """
}
workflow {
    SWAVE_REPORTING(file(params.evidence,checkIfExists:true),file(params.prepared,checkIfExists:true),
        file("${projectDir}/../../py_scripts/swave_summary.py"),file("${projectDir}/../../r_scripts/swave_summary.R"))
}
