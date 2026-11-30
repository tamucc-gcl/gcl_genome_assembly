process PANGENOME_VARIABILITY {
    tag "${taxid}:CLIP"
    cpus 1
    memory '24 GB'
    time '12h'
    conda 'conda-forge::python=3.11 conda-forge::numpy=1.26.4'
    publishDir "${params.outdir}/pangenome/${taxid}/sharing/variability",mode:params.publish_dir_mode,
        pattern:'variability/*',saveAs:{it.replaceFirst('^variability/','')}
    input:
    tuple val(taxid),path(gfa),path(tables,stageAs:'sharing/*')
    path(helpers)
    output:
    tuple val(taxid),path('variability/*'),emit:tables
    path('variability/carrier_versions.tsv'),emit:versions
    script:
    """
    set -euo pipefail
    python3 pangenome_variability.py --gfa '${gfa}' --directory sharing --out variability \\
        --maximum-exact ${params.pangenome_variability_max_exact} --replicates ${params.pangenome_variability_replicates} \\
        --seed ${params.pangenome_variability_seed} --work-budget ${params.pangenome_variability_work_budget}
    printf 'process\\ttool\\tversion\\n%s\\tpython\\t%s\\n%s\\tnumpy\\t%s\\n' '${task.process}' \\
        "\$(python3 -c 'import platform;print(platform.python_version())')" '${task.process}' \\
        "\$(python3 -c 'import numpy;print(numpy.__version__)')" > variability/carrier_versions.tsv
    """
}

process PANGENOME_RETAINED_QC {
    tag "${taxid}"
    cpus 1
    memory '8 GB'
    time '8h'
    conda 'conda-forge::python=3.11'
    publishDir "${params.outdir}/pangenome/${taxid}/qc/retained",mode:params.publish_dir_mode,
        pattern:'retained/*',saveAs:{it.replaceFirst('^retained/','')}
    input:
    tuple val(taxid),path(bundle),path(identities),path(tables,stageAs:'sources/*'),path(mappings,stageAs:'alignments/*')
    path(helpers)
    output:
    tuple val(taxid),path('retained/*'),emit:tables
    script:
    def gaf=(mappings instanceof Collection ? mappings : [mappings]).find { it.name.endsWith('.gaf.gz') || it.name.endsWith('.gaf') }
    def option=gaf ? "--gaf '${gaf}'" : ''
    """
    python3 pangenome_qc_evidence.py --directory sources --bundle '${bundle}' --identities '${identities}' --out retained ${option}
    """
}

process PANGENOME_NODE_DEGREE {
    tag "${taxid}:CLIP"
    label 'cactus_tools'
    publishDir "${params.outdir}/pangenome/${taxid}/qc/degree",mode:params.publish_dir_mode,
        pattern:'degree/*',saveAs:{it.replaceFirst('^degree/','')}
    input:
    tuple val(taxid),path(og),path(provenance)
    output:
    tuple val(taxid),path('degree/*'),emit:tables
    path('degree/degree_versions.tsv'),emit:versions
    script:
    """
    set -euo pipefail
    mkdir degree
    expected=\$(awk -F'\\t' 'NR==2 {print \$4}' '${provenance}')
    actual=\$(sha256sum '${og}' | cut -d' ' -f1)
    if [[ ! "\$expected" =~ ^[a-f0-9]{64}\$ || "\$actual" != "\$expected" ]]; then
        echo 'Graph SHA-256 differs from the accepted ODGI identity' >&2; exit 1
    fi
    cp '${provenance}' degree/graph_identity.tsv
    odgi degree -i '${og}' -d | gzip -1 > degree/degree_nodes.tsv.gz
    test -s degree/degree_nodes.tsv.gz
    printf 'process\\ttool\\tversion\\n%s\\todgi\\t%s\\n' '${task.process}' "\$(odgi version | head -n 1)" > degree/degree_versions.tsv
    """
}

process PANGENOME_DEGREE_SUMMARY {
    tag "${taxid}"
    cpus 1
    memory '1 GB'
    time '2h'
    conda 'conda-forge::python=3.11'
    publishDir "${params.outdir}/pangenome/${taxid}/qc/degree",mode:params.publish_dir_mode,
        pattern:'degree/*',saveAs:{it.replaceFirst('^degree/','')}
    input:
    tuple val(taxid),path(tables,stageAs:'native/*')
    path(helpers)
    output:
    tuple val(taxid),path('degree/*'),emit:tables
    script:
    """
    python3 pangenome_qc_evidence.py --degree native/degree_nodes.tsv.gz --out degree
    """
}

process PANGENOME_QC_EXTENSION_PLOTS {
    tag "${taxid}:${kind}"
    cpus 1
    memory '2 GB'
    time '1h'
    conda 'conda-forge::r-base=4.3.3 conda-forge::r-ggplot2=3.5.2 conda-forge::r-readr=2.1.5 conda-forge::r-patchwork=1.3.0 conda-forge::r-scales=1.3.0'
    publishDir { kind=='variability' ? "${params.outdir}/pangenome/${taxid}/sharing/variability" : "${params.outdir}/pangenome/${taxid}/qc/${kind}" },
        mode:params.publish_dir_mode,pattern:'plots/*',saveAs:{it.replaceFirst('^plots/','')}
    input:
    tuple val(taxid),val(kind),path(tables,stageAs:'inputs/*')
    path(plotter)
    output:
    tuple val(taxid),path('plots/*report.md'),emit:report
    path('plots/plot_versions.tsv'),emit:versions
    tuple val(taxid),path('plots/*'),emit:files
    script:
    """
    Rscript '${plotter}' inputs plots '${kind}'
    """
}
