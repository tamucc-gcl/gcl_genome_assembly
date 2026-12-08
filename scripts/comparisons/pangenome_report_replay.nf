nextflow.enable.dsl=2

process REPLAY_REPORTS {
    cpus 2
    memory '12 GB'
    time '3h'
    scratch false
    errorStrategy 'terminate'
    conda 'conda-forge::python=3.11 conda-forge::r-base=4.3.3 conda-forge::r-tidyverse=2.0.0 conda-forge::r-jsonlite=2.0.0 conda-forge::r-ggplot2=3.5.2 conda-forge::r-patchwork=1.3.0 conda-forge::r-ape=5.8 conda-forge::r-ggrepel=0.9.6 conda-forge::r-readr=2.1.5'
    input:
    path scripts
    val project
    val taxid
    val report_task
    val prepared
    output:
    path 'results'
    script:
    """
    export PYTHONDONTWRITEBYTECODE=1 TZ=UTC
    python3 replay_pangenome_reports.py '${project}' '${taxid}' '${report_task}' '${prepared}'
    """
}

workflow {
    def repo = "${projectDir}/../.."
    def scripts = [file("${projectDir}/replay_pangenome_reports.py",checkIfExists:true)]
    scripts += ['generate_main_report','pangenome_comparison_plots','pangenome_read_qc','pangenome_qc_extensions',
        'pangenome_private_cohort','pangrowth','swave_summary'].collect { file("${repo}/r_scripts/${it}.R",checkIfExists:true) }
    scripts += ['validate_report','pangenome_optional','pangenome_private_report','pangrowth_pilot',
        'swave_summary'].collect { file("${repo}/py_scripts/${it}.py",checkIfExists:true) }
    REPLAY_REPORTS(scripts,params.replay_project,params.replay_taxid.toString(),params.replay_task,params.replay_prepared)
}
