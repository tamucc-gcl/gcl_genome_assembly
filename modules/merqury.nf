/*
========================================================================================
    MERQURY MODULE (OPTIMIZED)
========================================================================================
    K-mer based assembly evaluation using a pre-built meryl database.
    Variable haplotype count (Phase 2): merqury.sh accepts one (haploid) or two
    (diploid) assemblies. Caller (assembly_qc.nf) passes the ordered FASTA list.
========================================================================================
*/

process MERQURY {
    tag "${sample_id}"
    label 'merqury'

    publishDir "${params.outdir}/qc/assembly/merqury/${qc_label}/${sample_id}",
        mode: params.publish_dir_mode, pattern: 'spectra/*'

    input:
    tuple val(sample_id), path(fastas), path(meryl_db)

    val qc_label

    output:
    tuple val(sample_id), val(qc_label), path("spectra/*"), emit: spectra
    tuple val(sample_id), path("${sample_id}_merqury"), emit: results
    path "versions.tsv", emit: versions

    script:
    // Assemblies are staged in the task dir; merqury runs from a subdir, so prefix with ../
    def asm_args = (fastas instanceof List ? fastas : [fastas]).collect { "../${it}" }.join(' ')
    """
    set -eo pipefail
    mkdir -p ${sample_id}_merqury spectra
    cd ${sample_id}_merqury

    # Run Merqury using pre-built k-mer database (1 assembly = haploid, 2 = diploid)
    merqury.sh \\
        ../${meryl_db} \\
        ${asm_args} \\
        ${sample_id}

    # Check every assembly and the combined spectrum if produced.
    shopt -s nullglob
    histograms=(*.spectra-cn.hist)
    (( \${#histograms[@]} >= ${fastas instanceof List ? fastas.size() : 1} )) || {
        echo "Missing Merqury copy-number histogram" >&2
        exit 1
    }
    for hist in "\${histograms[@]}"; do
        prefix=\${hist%.hist}
        if [[ ! -s "\$hist" || ! -s "\$prefix.ln.png" ]]; then
            echo "Incomplete Merqury spectrum for \$prefix" >&2
            tail -30 *.spectra-cn.log >&2 || true
            exit 1
        fi
        cp "\$hist" "\$prefix".*.png ../spectra/
    done

    printf 'meryl\t%s\n' "\$(meryl --version 2>&1 | sed 's/meryl //')" > ../versions.tsv
    """

    stub:
    """
    mkdir -p ${sample_id}_merqury spectra
    touch spectra/${sample_id}.spectra-cn.ln.png
    touch ${sample_id}_merqury/${sample_id}.qv
    touch ${sample_id}_merqury/${sample_id}.completeness.stats
    touch versions.tsv
    """
}
