/*
========================================================================================
    FILTER ORGANELLE CONTIGS MODULE  (was FILTER_MITO_CONTIGS)
========================================================================================
    Removes organelle contigs (mitochondrial AND, for plants, plastid) from the nuclear
    assembly, using the assembled organelle sequences as bait.
    Repo location: modules/filter_organelle.nf

    Generalisation of the old mito-only filter: instead of a single mitogenome, it takes ALL
    organelle assemblies for the sample (from ORGANELLE.out.assemblies, grouped per sample),
    concatenates them into one bait, and removes any contig with high identity+coverage to it.
    This keeps organelle contigs out of purge_dups (extreme coverage), scaffolding (no Hi-C),
    and decontamination (false positives).

    Runs per-haplotype over ch_contigs (one instance handles both haplotypes).

    Input:
    - meta + assembly_fasta + organelle_fastas (one or more; concatenated into the bait)
    Output:
    - filtered:          nuclear assembly with organelle contigs removed
    - organelle_contigs: the removed contigs (for verification)
    - filter_stats:      filtering statistics
========================================================================================
*/

process FILTER_ORGANELLE {
    tag "${meta.id}"
    label 'filter_mito_contigs'

    publishDir "${params.outdir}/assembly/contig/organelle_filtered", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(assembly_fasta), path(organelle_fastas)

    output:
    tuple val(meta), path("${meta.id}.organelle_filtered.fasta"),   emit: filtered
    tuple val(meta), path("${meta.id}.organelle_contigs.fasta"),    emit: organelle_contigs
    tuple val(meta), path("${meta.id}.organelle_filter_stats.tsv"), emit: filter_stats

    script:
    def min_identity = params.mitohifi_filter_min_identity ?: 90
    def min_coverage = params.mitohifi_filter_min_coverage ?: 50
    """
    set -euo pipefail

    echo "[FILTER_ORGANELLE] Filtering organelle contigs from ${meta.id}"
    echo "[FILTER_ORGANELLE] Min identity: ${min_identity}%  min query coverage: ${min_coverage}%"

    # Concatenate all organelle assemblies for this sample into one bait
    cat ${organelle_fastas} > organelle_bait.fasta
    echo "[FILTER_ORGANELLE] Bait sequences: \$(grep -c '^>' organelle_bait.fasta || echo 0)"

    TOTAL_CONTIGS=\$(grep -c '^>' ${assembly_fasta})
    echo "[FILTER_ORGANELLE] Total contigs in assembly: \${TOTAL_CONTIGS}"

    # 1) Align assembly contigs to the organelle bait
    minimap2 -x asm5 -t ${task.cpus} --secondary=no \\
        organelle_bait.fasta ${assembly_fasta} -o alignments.paf

    # Keep the single-hit removal rule. Report the strongest qualifying span
    # plus the union of all identity-passing query intervals, including split
    # hits across the origin or multiple references. PAF coordinates are half-open.
    LC_ALL=C sort -k1,1 -k3,3n alignments.paf | \\
    awk -v min_id=${min_identity} -v min_cov=${min_coverage} '
    BEGIN { OFS="\\t" }
    function emit() {
        if (selected) print name, len, best_id, best_cov, bp, 100*bp/len, len-bp, hits, targets
    }
    \$1 != name {
        emit()
        name=\$1; len=\$2; selected=bp=last=hits=best_cov=0; targets=""
    }
    \$11 > 0 && len > 0 {
        pid=100*\$10/\$11
        if (pid < min_id) next
        qcov=100*(\$4-\$3)/len
        if (qcov >= min_cov && (!selected || qcov > best_cov || (qcov == best_cov && pid > best_id))) {
            selected=1; best_id=pid; best_cov=qcov
        }
        if (\$4 > last) {
            bp += \$4 - (\$3 > last ? \$3 : last)
            last=\$4
        }
        hits++
        if (seen[\$6] != name) {
            targets=targets (targets ? "," : "") \$6
            seen[\$6]=name
        }
    }
    END { emit() }
    ' > organelle_contig_ids.tsv

    ORG_COUNT=\$(wc -l < organelle_contig_ids.tsv)
    echo "[FILTER_ORGANELLE] Identified \${ORG_COUNT} organelle contig(s)"

    # 3) Split into organelle and non-organelle
    if [ "\${ORG_COUNT}" -gt 0 ]; then
        cut -f1 organelle_contig_ids.tsv > organelle_names.txt
        samtools faidx ${assembly_fasta}
        xargs -a organelle_names.txt samtools faidx ${assembly_fasta} \\
            > ${meta.id}.organelle_contigs.fasta
        awk 'NR==FNR {excl[\$1]=1; next}
             /^>/ { name=substr(\$1,2); skip=(name in excl)?1:0 }
             !skip {print}
        ' organelle_names.txt ${assembly_fasta} \\
            > ${meta.id}.organelle_filtered.fasta
    else
        echo "[FILTER_ORGANELLE] No organelle contigs detected; assembly unchanged"
        cp ${assembly_fasta} ${meta.id}.organelle_filtered.fasta
        touch ${meta.id}.organelle_contigs.fasta
    fi

    # 4) Stats
    FILTERED_CONTIGS=\$(awk '/^>/{n++} END {print n+0}' ${meta.id}.organelle_filtered.fasta)
    ORG_TOTAL_BP=0
    [ "\${ORG_COUNT}" -gt 0 ] && ORG_TOTAL_BP=\$(grep -v '^>' ${meta.id}.organelle_contigs.fasta | tr -d '\\n' | wc -c)

    UNALIGNED_BP=\$(awk '{bp+=\$7} END {print bp+0}' organelle_contig_ids.tsv)
    cat > ${meta.id}.organelle_filter_stats.tsv <<EOF
haplotype_id\ttotal_contigs\torganelle_contigs_removed\torganelle_total_bp\tremaining_contigs\tunaligned_bp
${meta.id}\t\${TOTAL_CONTIGS}\t\${ORG_COUNT}\t\${ORG_TOTAL_BP}\t\${FILTERED_CONTIGS}\t\${UNALIGNED_BP}
EOF
    if [ "\${ORG_COUNT}" -gt 0 ]; then
        echo "" >> ${meta.id}.organelle_filter_stats.tsv
        echo "# Removed contigs (name, length, best_span_identity_pct, best_span_query_pct, union_bp, union_pct, unaligned_bp, hits, targets):" >> ${meta.id}.organelle_filter_stats.tsv
        cat organelle_contig_ids.tsv >> ${meta.id}.organelle_filter_stats.tsv
    fi

    echo "[FILTER_ORGANELLE] Removed \${ORG_COUNT} contig(s) (\${ORG_TOTAL_BP} bp); \${FILTERED_CONTIGS} remain"
    """

    stub:
    """
    cp ${assembly_fasta} ${meta.id}.organelle_filtered.fasta
    touch ${meta.id}.organelle_contigs.fasta
    printf 'haplotype_id\\ttotal_contigs\\torganelle_contigs_removed\\torganelle_total_bp\\tremaining_contigs\\tunaligned_bp\\n${meta.id}\\t100\\t0\\t0\\t100\\t0\\n' > ${meta.id}.organelle_filter_stats.tsv
    """
}
