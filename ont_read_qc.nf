nextflow.enable.dsl = 2

include { parseSampleSheet } from './functions/input_validation'
include { TRIM_SHORTREAD } from './modules/trim_shortread'
include { SHORTREAD_QC as RAW_QC } from './workflows/shortread_qc'
include { SHORTREAD_QC as TRIMMED_QC } from './workflows/shortread_qc'
include { ONT_SCAN; SHOTGUN_KMERS; SHOTGUN_GENOMESCOPE; ONT_REPORT; ONT_OVERVIEW } from './modules/ont_read_qc'

workflow {
    if (!params.sample_sheet) error 'Supply --sample_sheet with sample_id and ont_fastq'
    def sheet = parseSampleSheet(params.sample_sheet, params.hic_readsets, true)
    def capacity = params.ont_qc_sample_size as int
    if (capacity < 0 || capacity > 100000) error 'ont_qc_sample_size must be between 0 and 100000'
    if (!(params.jellyfish_hash_size.toString() ==~ /[1-9][0-9]*[kKmMgG]?/)) error 'Invalid jellyfish_hash_size'
    if (!(params.kmer_size.toString() ==~ /[1-9][0-9]*/)) error 'Expected a positive kmer_size'
    sheet.samples.each { meta, reads ->
        def g = meta.haploid_genome_size?.toString()
        if (g && g != 'auto' && !(g ==~ /[1-9][0-9]*[kKmMgG]?/)) error "Invalid haploid_genome_size for ${meta.sample}"
        if (meta.hic) log.info "${meta.sample}: Hi-C recorded for input validation only"
    }
    def inputs = Channel.fromList(sheet.samples)
    def scanner = file("${projectDir}/py_scripts/ont_read_stats.py", checkIfExists: true)
    def renderer = file("${projectDir}/py_scripts/ont_read_report.py", checkIfExists: true)

    ONT_SCAN(inputs.map { m,r -> tuple(m, r.ont_fastq) }, scanner, capacity, params.ont_qc_seed as int)

    // One keyed context per sample, including samples without shotgun data.
    contexts = inputs.filter { m,r -> !m.shortread }.map { m,r -> tuple(m.sample, [], []) }
    if (sheet.capabilities.shortread) {
        shotgun = inputs.filter { m,r -> m.shortread }.map { m,r -> tuple(m,r.sr_r1,r.sr_r2) }
        RAW_QC(shotgun, 'raw')
        TRIM_SHORTREAD(shotgun)
        TRIMMED_QC(TRIM_SHORTREAD.out.trimmed_reads, 'trimmed')
        SHOTGUN_KMERS(TRIM_SHORTREAD.out.trimmed_reads)
        SHOTGUN_GENOMESCOPE(SHOTGUN_KMERS.out.histogram)
        models = SHOTGUN_GENOMESCOPE.out.result.map { m,dir -> tuple(m.sample,dir) }
            .join(TRIM_SHORTREAD.out.json.map { m,j -> tuple(m.sample,j) }, failOnMismatch:true, failOnDuplicate:true)
        contexts = contexts.mix(models)
    }
    ready = ONT_SCAN.out.metrics.map { m,scan -> tuple(m.sample,m,scan) }
        .join(contexts, failOnMismatch:true, failOnDuplicate:true)
        .map { id,m,scan,model,stats -> tuple(m,scan,model,stats) }
    ONT_REPORT(ready, renderer, file("${projectDir}/r_scripts/ont_read_qc.R", checkIfExists: true))
    ONT_OVERVIEW(ONT_REPORT.out.report.map { m,dir -> dir }.toList(), renderer, sheet.samples.size())
}
