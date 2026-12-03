/* Read-only native topology decomposition, original-path attribution and R presentation. */
process PANGENOME_COMPONENT_NATIVE {
    tag "${taxid}:CLIP topology"
    cpus 2
    // Full-CLIP pilot peaked at 183.7 GB; retain production headroom.
    memory '256 GB'
    time '12h'
    conda 'bioconda::odgi=0.9.4 conda-forge::python=3.11 conda-forge::pyyaml=6.0.2'
    input:
    tuple val(taxid),path(og),path(stats,stageAs:'accepted.odgi.yaml'),path(identity,stageAs:'accepted_identity.tsv')
    path(splitter)
    output:
    tuple val(taxid),path('native'),emit:files
    script:
    """
    set -euo pipefail
    python3 - <<'PY'
    import csv
    with open('accepted_identity.tsv') as f: rows=list(csv.DictReader(f,delimiter='\\t'))
    assert len(rows)==1 and rows[0]['graph_role']=='CLIP' and rows[0]['taxid']=='${taxid}', 'Expected one matching CLIP identity'
    PY
    expected=\$(awk -F'\\t' 'NR==2 {print \$4}' accepted_identity.tsv)
    actual=\$(sha256sum '${og}' | cut -d' ' -f1)
    [[ "\$expected" =~ ^[a-f0-9]{64}\$ && "\$actual" == "\$expected" ]] || { echo 'Accepted CLIP SHA-256 mismatch' >&2; exit 1; }
    bytes=\$(stat -Lc '%s' '${og}');available=\$(df -PB1 . | awk 'NR==2 {print \$4}')
    (( available >= 3 * bytes )) || { echo 'Insufficient temporary space: reserve three OG file sizes' >&2; exit 1; }
    mkdir native
    cp accepted.odgi.yaml accepted_identity.tsv native/
    odgi view -i '${og}' -g | python3 '${splitter}' --expected accepted.odgi.yaml --out native
    mv native/topology.gfa topology.gfa
    odgi build -g topology.gfa -o topology.og -t ${task.cpus} > native/build.stdout.txt 2> native/build.stderr.txt
    # Relative prefix is mandatory for pinned explode; it prepends ./ itself.
    # No paths in the topology copy: cross-component path steps are attributed
    # separately from the unchanged original walk export.
    odgi explode -i topology.og -g -p native/part -t 1 -P > native/explode.stdout.txt 2> native/explode.stderr.txt
    test -n "\$(find native -maxdepth 1 -name 'part.*.gfa' -print -quit)"
    printf 'process\\ttool\\tversion\\n%s\\todgi\\t%s\\n' '${task.process}' "\$(odgi version | head -n 1)" > native/component_native_versions.tsv
    """
}

process PANGENOME_COMPONENT_SUMMARY {
    tag "${taxid}"
    cpus 1
    memory '24 GB'
    time '8h'
    conda 'conda-forge::python=3.11 conda-forge::numpy=1.26.4'
    input:
    tuple val(taxid),path(directory),path(identities)
    path(helpers)
    output:
    tuple val(taxid),path('evidence/*'),emit:files
    script:
    """
    set -euo pipefail
    python3 pangenome_components.py --directory '${directory}' --ledger '${identities}' --out evidence
    cp '${directory}/accepted_identity.tsv' '${directory}/accepted.odgi.yaml' '${directory}/export_scope.json' \\
       '${directory}/component_native_versions.tsv' evidence/
    printf 'process\\ttool\\tversion\\n%s\\tpython\\t%s\\n%s\\tnumpy\\t%s\\n' '${task.process}' \\
        "\$(python3 -c 'import platform;print(platform.python_version())')" '${task.process}' \\
        "\$(python3 -c 'import numpy;print(numpy.__version__)')" > evidence/component_summary_versions.tsv
    """
}

process PANGENOME_COMPONENT_PLOTS {
    tag "${taxid}"
    cpus 1
    memory '4 GB'
    time '1h'
    conda 'conda-forge::r-base=4.3.3 conda-forge::r-ggplot2=3.5.2 conda-forge::r-readr=2.1.5 conda-forge::r-jsonlite=2.0.0 conda-forge::r-patchwork=1.3.0'
    publishDir "${params.outdir}/pangenome/${taxid}/qc/components",mode:params.publish_dir_mode,
        pattern:'components/*',saveAs:{it.replaceFirst('^components/','')}
    input:
    tuple val(taxid),path(tables,stageAs:'tables/*')
    path(plotter)
    output:
    tuple val(taxid),path('components/component_report.md'),emit:report
    tuple val(taxid),path('components/*'),emit:files
    path('components/*versions.tsv'),emit:versions
    script:
    """
    mkdir components
    cp -L tables/* components/
    Rscript '${plotter}' components
    """
}

workflow PANGENOME_COMPONENTS {
    take:
    ch_graph
    ch_identities
    splitter
    helpers
    plotter
    main:
    PANGENOME_COMPONENT_NATIVE(ch_graph,splitter)
    PANGENOME_COMPONENT_SUMMARY(PANGENOME_COMPONENT_NATIVE.out.files.join(ch_identities),helpers)
    PANGENOME_COMPONENT_PLOTS(PANGENOME_COMPONENT_SUMMARY.out.files,plotter)
    emit:
    report=PANGENOME_COMPONENT_PLOTS.out.report
    files=PANGENOME_COMPONENT_PLOTS.out.files
    versions=PANGENOME_COMPONENT_PLOTS.out.versions
}
