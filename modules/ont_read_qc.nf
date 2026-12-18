/* The full scan is independent of plot settings and the Illumina model. */
process ONT_SCAN {
    tag "${meta.sample}"
    label 'ont_scan'
    input:
    tuple val(meta), path(reads, stageAs: 'ont.fastq.gz')
    path scanner
    val sample_size
    val seed
    output:
    tuple val(meta), path("scan"), emit: metrics
    script:
    """
    set -euo pipefail
    export OPENBLAS_NUM_THREADS=1
    pigz -dc -p 2 ont.fastq.gz | python3 -u ${scanner} --sample '${meta.sample}' --out scan --capacity ${sample_size} --seed ${seed}
    pigz --version > scan/pigz_version.txt 2>&1
    """
}

process SHOTGUN_KMERS {
    tag "${meta.sample}"
    label 'ont_kmers'
    publishDir "${params.outdir}/est_genome_size/${meta.sample}", mode: 'copy'
    input:
    tuple val(meta), path(r1, stageAs: 'R1.fastq.gz'), path(r2, stageAs: 'R2.fastq.gz')
    output:
    tuple val(meta), path('reads.histo'), emit: histogram
    path 'jellyfish_version.txt'
    script:
    """
    set -euo pipefail
    pigz -dc -p 2 R1.fastq.gz R2.fastq.gz | jellyfish count -C -m ${params.kmer_size} \\
        -s ${params.jellyfish_hash_size} -t ${Math.max(1,task.cpus-3)} -o reads.jf /dev/fd/0
    jellyfish histo -t ${task.cpus} reads.jf > reads.histo
    test -s reads.histo
    jellyfish --version > jellyfish_version.txt
    """
}

process SHOTGUN_GENOMESCOPE {
    tag "${meta.sample}"
    label 'ont_model'
    publishDir "${params.outdir}/est_genome_size/${meta.sample}", mode: 'copy'
    input:
    tuple val(meta), path(hist)
    output:
    tuple val(meta), path('model'), emit: result
    script:
    """
    set -euo pipefail
    mkdir model
    genomescope2 -v > model/version.txt 2>&1
    rc=0
    genomescope2 -i ${hist} -o fit -k ${params.kmer_size} -p ${meta.ploidy} --verbose > model/fit.log 2>&1 || rc=\$?
    echo "\$rc" > model/exitcode.txt
    for f in fit/*.png fit/*.txt; do
        if [[ -s "\$f" ]]; then cp "\$f" model/; fi
    done
    if [[ "\$rc" -ne 0 || ! -s model/summary.txt ]]; then
        echo 'GenomeScope fit unavailable. Inspect model/fit.log.' >&2
    fi
    """
}

process ONT_REPORT {
    tag "${meta.sample}"
    label 'ont_report'
    publishDir "${params.outdir}/qc/ont/${meta.sample}", mode: 'copy'
    input:
    tuple val(meta), path(scan), path(model), path(fastp)
    path renderer
    path plot_script
    output:
    tuple val(meta), path('report'), emit: report
    script:
    def modelArg = meta.shortread ? "--model '${model}'" : ""
    if (fastp) modelArg += " --fastp '${fastp}'"
    def size = meta.haploid_genome_size?.toString()
    def sizeArg = size && size != 'auto' ? "--size '${size}'" : ''
    """
    set -euo pipefail
    export OPENBLAS_NUM_THREADS=1
    python3 ${renderer} --scan ${scan} --out report ${modelArg} ${sizeArg} \\
        --ploidy ${meta.ploidy} --outputs ${meta.n_hap} --k ${params.kmer_size} --plot-script '${plot_script}'
    """
}

process ONT_OVERVIEW {
    label 'ont_report'
    publishDir "${params.outdir}/qc/ont", mode: 'copy'
    input:
    path reports, stageAs: 'samples????/*'
    path renderer
    val expected
    output:
    path 'read_qc.md'
    path 'read_qc.tsv'
    script:
    """
    python3 ${renderer} --overview samples*/report --out . --expected ${expected}
    """
}
