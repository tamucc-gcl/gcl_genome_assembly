nextflow.enable.dsl=2
params.pilot_start=1000000
params.pilot_span=1000000

process GRETL_PILOT_EXTRACT {
    container 'docker://quay.io/comparative-genomics-toolkit/cactus:v3.2.1'
    cpus 4
    memory '128 GB'
    time '4h'
    errorStrategy 'terminate'
    input:
    path(og)
    path(identities)
    path(groups)
    path(provenance)
    path(helper)
    output:
    path('prepared/*'),emit:files
    script:
    """
    set -euo pipefail
    mkdir prepared
    expected=\$(awk -F'\\t' 'NR==2 {print \$4}' '${provenance}')
    actual=\$(sha256sum '${og}' | cut -d' ' -f1)
    [[ "\$expected" =~ ^[a-f0-9]{64}\$ && "\$expected" == "\$actual" ]] || { echo 'Accepted graph SHA-256 mismatch' >&2; exit 1; }
    cp '${provenance}' prepared/source_graph_identity.tsv
    python3 '${helper}' select --identities '${identities}' --groups '${groups}' --out prepared/selection.json \\
        --start ${params.pilot_start} --span ${params.pilot_span}
    region=\$(python3 -c 'import json;print(json.load(open("prepared/selection.json"))["path_range"])')
    # extract -O compacts its OUTPUT; ODGI 0.9.4 still requires compact INPUT IDs.
    # Use a disposable copy without changing relative order or the accepted graph.
    source_bytes=\$(stat -Lc '%s' '${og}')
    required_bytes=\$((2 * source_bytes))
    available_bytes=\$(df -PB1 . | awk 'NR==2 {print \$4}')
    if (( available_bytes < required_bytes )); then
        echo "Insufficient task disk for disposable ID compaction: need \$required_bytes bytes, available \$available_bytes" >&2
        exit 1
    fi
    printf 'source_bytes\\trequired_free_bytes\\tavailable_free_bytes\\tinput_id_policy\\n%s\\t%s\\t%s\\t%s\\n' \\
        "\$source_bytes" "\$required_bytes" "\$available_bytes" \\
        'disposable odgi sort -O; relative node order retained; accepted graph unchanged' > prepared/extraction_preparation.tsv
    odgi sort -i '${og}' -o extract_input.og -O -t ${task.cpus}
    odgi extract -i extract_input.og -r "\$region" -c 1 -d 0 -O -t ${task.cpus} -o regional.og
    odgi view -i regional.og -g > regional.gfa
    python3 '${helper}' prepare --gfa regional.gfa --identities '${identities}' --out prepared
    odgi stats -i regional.og -m > prepared/region.odgi.stats.yaml
    printf 'process\\ttool\\tversion\\nGRETL_PILOT_EXTRACT\\todgi\\t%s\\n' "\$(odgi version | head -n 1)" > prepared/odgi_versions.tsv
    """
}

process GRETL_PILOT_STATS {
    tag "${unit}"
    cpus 4
    memory '16 GB'
    time '2h'
    errorStrategy 'terminate'
    conda 'bioconda::gretl=0.1.1=hc1c3326_2'
    input:
    tuple val(unit),path(gfa)
    path(helper)
    output:
    path('raw/*'),emit:files
    script:
    """
    set -euo pipefail
    python3 '${helper}' native --gfa '${gfa}' --unit '${unit}' --out raw --threads ${task.cpus}
    """
}

process GRETL_PILOT_PRESENTATION {
    cpus 1
    memory '4 GB'
    time '1h'
    errorStrategy 'terminate'
    conda 'conda-forge::python=3.11 conda-forge::r-base=4.3.3 conda-forge::r-ggplot2=3.5.2 conda-forge::r-readr=2.1.5'
    publishDir "${params.outdir}",mode:params.publish_dir_mode,pattern:'pilot/*',saveAs:{it.replaceFirst('^pilot/','')}
    input:
    path(prepared,stageAs:'prepared/*')
    path(raw,stageAs:'raw/*')
    path(helper)
    path(plotter)
    output:
    path('pilot/*'),emit:files
    script:
    """
    set -euo pipefail
    mkdir -p pilot/prepared pilot/raw
    cp -L prepared/* pilot/prepared/
    cp -L raw/* pilot/raw/
    python3 '${helper}' report --prepared prepared --raw raw --out pilot/report
    Rscript '${plotter}' pilot/report
    """
}

workflow {
    if(!params.source || !params.baseline_qc || !params.taxid) error 'Supply --source, --baseline_qc and --taxid'
    def root=file("${params.source}/pangenome/${params.taxid}",checkIfExists:true)
    def helper=file("${projectDir}/gretl_pilot.py",checkIfExists:true)
    GRETL_PILOT_EXTRACT(file("${root}/${params.taxid}.og",checkIfExists:true),
        file("${root}/pangenome_identity.tsv",checkIfExists:true),file("${root}/sharing/haplotype.groups.tsv",checkIfExists:true),
        file("${params.baseline_qc}/pangenome/${params.taxid}/qc/graph_qc_provenance.tsv",checkIfExists:true),helper)
    GRETL_PILOT_STATS(GRETL_PILOT_EXTRACT.out.files.flatMap { files ->
        ['haplotype','individual'].collect { unit -> tuple(unit,files.find { it.name==unit+'.gfa' }) }
    },helper)
    GRETL_PILOT_PRESENTATION(GRETL_PILOT_EXTRACT.out.files,GRETL_PILOT_STATS.out.files.collect().map { it.flatten() },helper,
        file("${projectDir}/gretl_pilot.R",checkIfExists:true))
}
