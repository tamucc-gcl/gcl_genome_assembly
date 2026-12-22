/*
========================================================================================
    PURGE_DUPS MODULE
========================================================================================
    Remove haplotig duplications from genome assemblies using purge_dups
    Repo location: modules/purge_dups.nf

    Steps: map raw long reads (minimap2) -> coverage (pbcstat) -> cutoffs (calcuts) ->
    self-alignment (minimap2) -> identify dups (purge_dups) -> purged assembly (get_seqs)

    Inputs:
    - meta + assembly + long_reads
    Outputs:
    - purged_assembly: Assembly with haplotigs removed
    - haplotigs: Removed haplotig sequences
    - log: Processing log
========================================================================================
*/

process PURGE_DUPS {
    tag "${meta.id}"
    label 'purge_dups'

    publishDir "${params.outdir}/assembly/contig/purge_dups", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(assembly), path(long_reads)

    output:
    tuple val(meta), path("${meta.id}.purged.fa"), emit: purged_assembly
    tuple val(meta), path("${meta.id}.haplotigs.fa"), emit: haplotigs
    tuple val(meta), path("${meta.id}.purge_dups.log"), emit: log
    tuple val(meta), path("${meta.id}.purge_summary.tsv"), emit: summary
    tuple val(meta), path("${meta.id}.PB.stat"), path("${meta.id}.cutoffs"), path("${meta.id}.dups.bed"), emit: evidence
    path "versions.tsv", emit: versions

    script:
    def preset = meta.ont ? 'map-ont' : 'map-hifi'
    def minimap_threads = Math.max(1, task.cpus - 4)
    def pigz_threads = Math.min(4, task.cpus)
    """
    set -euo pipefail

    echo "=== purge_dups started ===" | tee ${meta.id}.purge_dups.log
    echo "Working directory: \$(pwd)" | tee -a ${meta.id}.purge_dups.log
    echo "" | tee -a ${meta.id}.purge_dups.log

    # Copy assembly to local file to avoid potential symlink issues with get_seqs
    echo "Copying assembly to local file..." | tee -a ${meta.id}.purge_dups.log
    cp ${assembly} assembly.fa

    echo "=== Step 1: Mapping long reads to assembly (${preset}) ===" | tee -a ${meta.id}.purge_dups.log
    minimap2 -x ${preset} -t ${minimap_threads} assembly.fa ${long_reads} | \\
        pigz -p ${pigz_threads} -c > aligned.paf.gz
    echo "Mapping complete" | tee -a ${meta.id}.purge_dups.log

    echo "=== Step 2: Calculating coverage statistics ===" | tee -a ${meta.id}.purge_dups.log
    pbcstat aligned.paf.gz 2>&1 | tee -a ${meta.id}.purge_dups.log

    echo "=== Step 3: Calculating coverage cutoffs ===" | tee -a ${meta.id}.purge_dups.log
    calcuts PB.stat > cutoffs 2>> ${meta.id}.purge_dups.log
    awk 'NF == 6 && \$1 >= 0 && \$6 > 0 { valid=1 } END { exit !valid }' cutoffs || {
        echo 'Invalid automatic purge_dups cutoffs. Inspect PB.stat and the calcuts log.' >&2
        exit 1
    }
    echo "Cutoffs:" | tee -a ${meta.id}.purge_dups.log
    cat cutoffs | tee -a ${meta.id}.purge_dups.log
    echo "" | tee -a ${meta.id}.purge_dups.log

    echo "=== Step 4: Splitting assembly for self-alignment ===" | tee -a ${meta.id}.purge_dups.log
    split_fa assembly.fa > split.fa
    echo "Split into \$(grep -c '^>' split.fa) sequences" | tee -a ${meta.id}.purge_dups.log

    echo "=== Step 5: Self-alignment ===" | tee -a ${meta.id}.purge_dups.log
    minimap2 -xasm5 -DP -t ${minimap_threads} split.fa split.fa | \\
        pigz -p ${pigz_threads} -c > split.self.paf.gz
    echo "Self-alignment complete" | tee -a ${meta.id}.purge_dups.log

    echo "=== Step 6: Identifying duplications ===" | tee -a ${meta.id}.purge_dups.log
    # CRITICAL: stdout goes to dups.bed, stderr (log messages) goes to log file
    # Do NOT use 2>&1 here or it corrupts the BED file!
    purge_dups -2 -T cutoffs -c PB.base.cov split.self.paf.gz > dups.bed 2>> ${meta.id}.purge_dups.log

    echo "dups.bed: \$(wc -l < dups.bed) lines" | tee -a ${meta.id}.purge_dups.log
    echo "First 10 lines of dups.bed:" | tee -a ${meta.id}.purge_dups.log
    head -10 dups.bed | tee -a ${meta.id}.purge_dups.log
    echo "" | tee -a ${meta.id}.purge_dups.log

    echo "=== Step 7: Generating purged assembly ===" | tee -a ${meta.id}.purge_dups.log

    if [ -s dups.bed ] && [ \$(wc -l < dups.bed) -gt 0 ]; then
        echo "Running: get_seqs -e dups.bed assembly.fa" | tee -a ${meta.id}.purge_dups.log
        get_seqs -e dups.bed assembly.fa 2>&1 | tee -a ${meta.id}.purge_dups.log
        echo "get_seqs completed" | tee -a ${meta.id}.purge_dups.log
    else
        echo "No duplications identified, using original assembly" | tee -a ${meta.id}.purge_dups.log
        cp assembly.fa purged.fa
        touch hap.fa
    fi

    # Calculate summary statistics
    echo "" | tee -a ${meta.id}.purge_dups.log
    echo "=== Summary ===" | tee -a ${meta.id}.purge_dups.log

    fasta_stats() {
        awk '/^>/{n++; next} {bp+=length} END {print n+0, bp+0}' "\$1"
    }
    test -s purged.fa && test -f hap.fa || { echo "Missing purge_dups output" >&2; exit 1; }
    read -r orig_n orig_size < <(fasta_stats assembly.fa)
    read -r purged_n purged_size < <(fasta_stats purged.fa)
    read -r hap_n hap_size < <(fasta_stats hap.fa)
    (( purged_n > 0 && purged_size > 0 && purged_size <= orig_size ))
    printf 'assembly\\tpreset\\tinput_records\\tinput_bp\\tretained_records\\tretained_bp\\tnet_removed_bp\\thaplotig_records\\thaplotig_bp\\tcandidate_intervals\\n' > ${meta.id}.purge_summary.tsv
    printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' '${meta.id}' '${preset}' \\
        "\$orig_n" "\$orig_size" "\$purged_n" "\$purged_size" "\$((orig_size-purged_size))" \\
        "\$hap_n" "\$hap_size" "\$(wc -l < dups.bed)" >> ${meta.id}.purge_summary.tsv

    echo "Original assembly size: \${orig_size}" | tee -a ${meta.id}.purge_dups.log
    echo "Purged assembly size: \${purged_size}" | tee -a ${meta.id}.purge_dups.log
    echo "Haplotigs removed: \${hap_size}" | tee -a ${meta.id}.purge_dups.log
    echo "Original contigs: \${orig_n}" | tee -a ${meta.id}.purge_dups.log
    echo "Purged contigs: \${purged_n}" | tee -a ${meta.id}.purge_dups.log
    echo "Haplotig contigs: \${hap_n}" | tee -a ${meta.id}.purge_dups.log

    # Rename outputs to include haplotype id
    mv purged.fa ${meta.id}.purged.fa
    mv hap.fa ${meta.id}.haplotigs.fa

    mv PB.stat ${meta.id}.PB.stat
    mv cutoffs ${meta.id}.cutoffs
    mv dups.bed ${meta.id}.dups.bed
    # Cleanup large intermediate files
    rm -f assembly.fa aligned.paf.gz split.fa split.self.paf.gz PB.base.cov

    echo "" | tee -a ${meta.id}.purge_dups.log
    echo "=== purge_dups completed successfully ===" | tee -a ${meta.id}.purge_dups.log
    printf 'purge_dups\t%s\n' "\$( purge_dups -h 2>&1 | sed -n 's/^Version:[[:space:]]*//p' | head -n1 || true )" > versions.tsv
    """

    stub:
    """
    touch ${meta.id}.purged.fa
    touch ${meta.id}.haplotigs.fa
    touch ${meta.id}.purge_dups.log
    touch ${meta.id}.purge_summary.tsv ${meta.id}.PB.stat ${meta.id}.cutoffs ${meta.id}.dups.bed
    touch versions.tsv
    """
}
