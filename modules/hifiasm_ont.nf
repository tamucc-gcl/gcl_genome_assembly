// ONT simplex reads go directly to hifiasm. No HiFi tuning flags or external filtering.
process HIFIASM_ONT {
    tag "${meta.sample}"
    label 'hifiasm_ont'
    publishDir "${params.outdir}/assembly/contig/hifiasm", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(reads, stageAs: 'ont.fastq.gz'), path(hic1, stageAs: 'hic1??/R1.fastq.gz'), path(hic2, stageAs: 'hic2??/R2.fastq.gz')

    output:
    tuple val(meta), path("${meta.sample}.{hap1,hap2,primary}.p_ctg.fasta"), emit: assemblies
    tuple val(meta), path("${meta.sample}.{hap1,hap2,primary}.p_ctg.gfa"), emit: gfa
    tuple val(meta), path("${meta.sample}.hifiasm.log"), emit: log
    path 'versions.tsv', emit: versions

    script:
    def primary = meta.n_hap == 1
    def useHiC = !primary && meta.hic && params.hifiasm_use_hic
    def opts = ['--ont']
    if (primary) opts << '--primary'
    if (useHiC) {
        def r1 = hic1 instanceof Collection ? hic1 : [hic1]
        def r2 = hic2 instanceof Collection ? hic2 : [hic2]
        if (!r1 || r1.size() != r2.size()) error "${meta.sample}: incomplete Hi-C pairs"
        opts << "--h1 ${r1.join(',')} --h2 ${r2.join(',')}"
    }
    if (params.hifiasm_ont_rl_cut != null) opts << "--rl-cut ${params.hifiasm_ont_rl_cut}"
    if (params.hifiasm_ont_sc_cut != null) opts << "--sc-cut ${params.hifiasm_ont_sc_cut}"
    def prefix = useHiC ? 'hic' : 'bp'
    def labels = primary ? ['primary'] : ['hap1','hap2']
    def convert = labels.collect { label ->
        def source = primary ? 'native.p_ctg.gfa' : "native.${prefix}.${label}.p_ctg.gfa"
        def target = "${meta.sample}.${label}.p_ctg"
        "mv ${source} ${target}.gfa\ngfatools gfa2fa ${target}.gfa > ${target}.fasta\ntest -s ${target}.fasta"
    }.join('\n')
    """
    set -euo pipefail
    hifiasm -t ${task.cpus} -o native ${opts.join(' ')} ${reads} 2> ${meta.sample}.hifiasm.log || {
        tail -n 50 ${meta.sample}.hifiasm.log >&2
        exit 1
    }
    ${convert}
    printf 'hifiasm\\t%s\\n' "\$(hifiasm --version)" > versions.tsv
    """

    stub:
    def labels = meta.n_hap == 1 ? ['primary'] : ['hap1','hap2']
    """
    touch ${meta.sample}.hifiasm.log versions.tsv
    ${labels.collect { "touch ${meta.sample}.${it}.p_ctg.{fasta,gfa}" }.join('\n')}
    """
}
