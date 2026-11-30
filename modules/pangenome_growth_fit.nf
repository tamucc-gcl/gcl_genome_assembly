process PANGENOME_GROWTH_FIT {
    tag "${taxid}"
    cpus 1
    memory '1 GB'
    time '30m'
    conda 'conda-forge::python=3.11'
    publishDir "${params.outdir}/pangenome/${taxid}/sharing/model_fit", mode: params.publish_dir_mode,
        pattern:'model_fit/*',saveAs:{ it.replaceFirst('^model_fit/','') }
    input:
    tuple val(taxid), path(tables,stageAs:'sharing/*')
    path(helpers)
    output:
    tuple val(taxid),path('model_fit/growth_model_report.md'),emit:report
    tuple val(taxid),path('model_fit/growth_model_*.tsv'),emit:tables
    script:
    """
    python3 pangenome_growth_fit.py --directory sharing --out model_fit \\
        --minimum ${params.pangenome_growth_fit_min_units} --cutoff ${params.pangenome_growth_open_cutoff}
    """
}
