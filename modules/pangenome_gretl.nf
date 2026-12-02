/* Gretl supplements native ODGI/Panacus measurements on the whole CLIP graph. */
process PANGENOME_GRETL_PREPARE {
    tag "${taxid}:whole CLIP"
    cpus 4
    memory '128 GB'
    time '8h'
    conda 'bioconda::odgi=0.9.4 conda-forge::python=3.11 conda-forge::numpy=1.26.4'
    input:
    tuple val(taxid),path(og),path(identities)
    path(helper)
    output:
    tuple val(taxid),path('prepared/*'),emit:files
    script:
    """
    set -euo pipefail
    mkdir prepared
    original_sha=\$(sha256sum '${og}' | cut -d' ' -f1)
    source_bytes=\$(stat -Lc '%s' '${og}')
    available=\$(df -PB1 . | awk 'NR==2 {print \$4}')
    # Compact OG plus two plain GFA group views; reserve three source sizes.
    if (( available < 3 * source_bytes )); then
        echo "Insufficient scratch for whole-graph Gretl preparation: need \$((3 * source_bytes)) bytes, available \$available" >&2; exit 1
    fi
    odgi sort -i '${og}' -o compact.og -O -t ${task.cpus}
    odgi view -i compact.og -g | python3 '${helper}' prepare --gfa - --identities '${identities}' \\
        --source-sha "\$original_sha" --out prepared
    printf 'process\\ttool\\tversion\\n%s\\todgi\\t%s\\n%s\\tnumpy\\t%s\\n' '${task.process}' \\
        "\$(odgi version | head -n 1)" '${task.process}' "\$(python3 -c 'import numpy;print(numpy.__version__)')" > prepared/prepare_versions.tsv
    """
}

process PANGENOME_GRETL_STATS {
    tag "${taxid}:${unit}"
    cpus 4
    // Full-CLIP acceptance peaked at 38.4 GB; preserve headroom on retry.
    memory { task.attempt == 1 ? '64 GB' : '128 GB' }
    time '24h'
    conda 'bioconda::gretl=0.1.1=hc1c3326_2'
    input:
    tuple val(taxid),val(unit),path(gfa)
    path(helper)
    output:
    tuple val(taxid),path('raw/*'),emit:files
    script:
    """
    python3 '${helper}' native --gfa '${gfa}' --unit '${unit}' --threads ${task.cpus} --out raw
    """
}

process PANGENOME_GRETL_REPORT {
    tag "${taxid}"
    cpus 1
    memory '4 GB'
    time '1h'
    conda 'conda-forge::python=3.11 conda-forge::r-base=4.3.3 conda-forge::r-ggplot2=3.5.2 conda-forge::r-readr=2.1.5'
    publishDir "${params.outdir}/pangenome/${taxid}/qc/gretl",mode:params.publish_dir_mode,
        pattern:'gretl/*',saveAs:{it.replaceFirst('^gretl/','')}
    input:
    tuple val(taxid),path(prepared,stageAs:'prepared/*'),path(raw,stageAs:'raw/*')
    path(helper)
    path(report_helper)
    path(plotter)
    output:
    tuple val(taxid),path('gretl/gretl_report.md'),emit:report
    tuple val(taxid),path('gretl/*'),emit:files
    path('gretl/*versions.tsv'),emit:versions
    script:
    """
    set -euo pipefail
    mkdir gretl
    cp -L prepared/* raw/* gretl/
    python3 '${report_helper}' --prepared prepared --raw raw --out gretl
    Rscript '${plotter}' gretl
    """
}

workflow PANGENOME_GRETL {
    take:
    ch_graph
    helper
    report_helper
    plotter
    main:
    PANGENOME_GRETL_PREPARE(ch_graph,helper)
    PANGENOME_GRETL_STATS(PANGENOME_GRETL_PREPARE.out.files.flatMap { taxid,files ->
        ['haplotype','individual'].collect { unit -> tuple(taxid,unit,files.find { it.name==unit+'.gfa' }) }
    },helper)
    ch_metadata=PANGENOME_GRETL_PREPARE.out.files.map { taxid,files -> tuple(taxid,files.findAll { !it.name.endsWith('.gfa') }) }
    ch_raw=PANGENOME_GRETL_STATS.out.files.groupTuple(size:2).map { taxid,files -> tuple(taxid,files.flatten()) }
    PANGENOME_GRETL_REPORT(ch_metadata.join(ch_raw),helper,report_helper,plotter)
    emit:
    report=PANGENOME_GRETL_REPORT.out.report
    files=PANGENOME_GRETL_REPORT.out.files
    versions=PANGENOME_GRETL_REPORT.out.versions
}
