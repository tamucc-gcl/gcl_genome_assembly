include { ONT_SCAN; ONT_REPORT; ONT_OVERVIEW } from '../modules/ont_read_qc'

workflow ONT_READ_QC {
    take:
    ch_input
    ch_declared_assemblies
    genome_results
    fastp
    expected

    main:
    def renderer = file("${projectDir}/py_scripts/ont_read_report.py", checkIfExists:true)
    def capacity = params.ont_qc_sample_size as int
    if (capacity < 0 || capacity > 100000) error 'ont_qc_sample_size must be between 0 and 100000'
    // Restore ploidy and any user-specified size only for the report.
    ont_reads = ch_input.filter { m,r -> m.ont }.map { m,r -> tuple(m.sample,r.ont_fastq) }
        .join(ch_declared_assemblies.filter { s,m -> m.ont })
        .map { s,fq,m -> tuple(m,fq) }
    ONT_SCAN(ont_reads, file("${projectDir}/py_scripts/ont_read_stats.py",checkIfExists:true),
        capacity, params.ont_qc_seed as int)
    ont_models = genome_results.filter { m,f -> m.ont }.map { m,f -> tuple(m.sample,f) }
        .mix(ont_reads.filter { m,f -> !m.shortread }.map { m,f -> tuple(m.sample,[]) })
    ont_fastp = fastp.filter { m,f -> m.ont }.map { m,f -> tuple(m.sample,f) }
        .mix(ont_reads.filter { m,f -> !m.shortread || !params.run_shortread_trim }.map { m,f -> tuple(m.sample,[]) })
    ready = ONT_SCAN.out.metrics.map { m,scan -> tuple(m.sample,m,scan) }
        .join(ont_models, failOnMismatch:true, failOnDuplicate:true)
        .join(ont_fastp, failOnMismatch:true, failOnDuplicate:true)
        .map { s,m,scan,model,stats -> tuple(m,scan,model,stats) }
    ONT_REPORT(ready, renderer, file("${projectDir}/r_scripts/ont_read_qc.R",checkIfExists:true))
    ONT_OVERVIEW(ONT_REPORT.out.report.map { m,dir -> dir }.toList(), renderer,
        expected)
}
