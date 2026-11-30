/* Additional consumers of the accepted CLIP graph; never rebuild or edit it. */
process PANGENOME_ODGI_QC {
    tag "${taxid}:CLIP"
    label 'cactus_tools'
    memory '128 GB'
    publishDir "${params.outdir}/pangenome/${taxid}/qc", mode: params.publish_dir_mode,
        pattern: 'qc/*', saveAs: { it.replaceFirst('^qc/', '') }
    input:
    tuple val(taxid), path(og)
    output:
    tuple val(taxid), path('qc/*.odgi.stats.yaml'), emit: yaml
    tuple val(taxid), path('qc/graph_qc_provenance.tsv'), emit: provenance
    path('qc/odgi_versions.tsv'), emit: versions
    script:
    """
    set -euo pipefail
    mkdir qc
    # ODGI 0.9.4 needs explicit -l/-s despite the -m help text. Use the
    # documented gap/orientation conventions explicitly as well.
    qc_graph='${og}'
    ordering='existing ODGI node order; 1D distances'
    if ! odgi stats -i "\$qc_graph" -m -l -s -g -d -t ${task.cpus} \\
        > qc/${taxid}.clip.odgi.stats.yaml 2> qc/odgi_stats.stderr.txt; then
        cat qc/odgi_stats.stderr.txt >&2
        if ! grep -q 'node IDs are not compacted' qc/odgi_stats.stderr.txt; then exit 1; fi
        # Old ODGI requires dense node IDs for these measurements. Optimize a
        # disposable task-local copy only; -O alone does not topologically sort.
        # The original accepted graph and all downstream graph handles stay intact.
        required=\$(stat -c '%s' '${og}')
        available=\$(df -PB1 . | awk 'NR==2 {print \$4}')
        if (( available < 2 * required )); then
            echo 'Insufficient task disk space for disposable ODGI ID compaction' >&2; exit 1
        fi
        odgi sort -i '${og}' -o qc_optimized.og -O -t ${task.cpus}
        qc_graph=qc_optimized.og
        ordering='disposable odgi sort -O ID compaction; relative node order retained; 1D distances'
        odgi stats -i "\$qc_graph" -m -l -s -g -d -t ${task.cpus} \\
            > qc/${taxid}.clip.odgi.stats.yaml 2> qc/odgi_stats_compacted.stderr.txt || {
                cat qc/odgi_stats_compacted.stderr.txt >&2; exit 1;
            }
    fi
    test -s qc/${taxid}.clip.odgi.stats.yaml
    grep -q '^mean_links_length:' qc/${taxid}.clip.odgi.stats.yaml
    grep -q '^sum_of_path_node_distances:' qc/${taxid}.clip.odgi.stats.yaml
    printf 'taxid\\tgraph_role\\tgraph_file\\tsha256\\tordering\\tcommand\\tcontainer\\n' > qc/graph_qc_provenance.tsv
    printf '%s\\tCLIP\\t%s\\t%s\\t%s\\todgi stats -m -l -s -g -d\\t%s\\n' \\
        '${taxid}' '${og}' "\$(sha256sum '${og}' | cut -d' ' -f1)" "\$ordering" '${task.container}' >> qc/graph_qc_provenance.tsv
    printf 'process\\ttool\\tversion\\n%s\\todgi\\t%s\\n' '${task.process}' "\$(odgi version | head -n 1)" > qc/odgi_versions.tsv
    """
}

process PANGENOME_QC_REPORT {
    tag "${taxid}"
    cpus 1
    memory '4 GB'
    time '1h'
    conda 'bioconda::multiqc=1.25.1 conda-forge::python=3.11 conda-forge::pyyaml=6.0.2'
    publishDir "${params.outdir}/pangenome/${taxid}/qc", mode: params.publish_dir_mode,
        pattern: 'qc/*', saveAs: { it.replaceFirst('^qc/', '') }
    input:
    tuple val(taxid), path(odgi_yaml), path(provenance), path(variant_stats)
    path(helper)
    output:
    tuple val(taxid), path('qc/graph_qc_report.md'), emit: report
    tuple val(taxid), path('qc/*'), emit: files
    path('qc/multiqc_versions.tsv'), emit: versions
    script:
    """
    set -euo pipefail
    mkdir -p qc inputs/odgi inputs/variants
    cp '${odgi_yaml}' inputs/odgi/
    cp '${variant_stats}' inputs/variants/${taxid}.gref.bcftools_stats.txt
    cp '${provenance}' qc/
    # Keep diagnostics in Nextflow's retained stdout even if task scratch is
    # removed before failed outputs can be published. pipefail preserves failure.
    multiqc inputs --module odgi --module bcftools --outdir qc --filename multiqc_report.html --force 2>&1 | tee qc/multiqc.log
    python3 '${helper}' --yaml '${odgi_yaml}' --provenance qc/graph_qc_provenance.tsv --out qc
    printf 'process\\ttool\\tversion\\n%s\\tmultiqc\\t%s\\n' '${task.process}' "\$(multiqc --version)" > qc/multiqc_versions.tsv
    """
}
