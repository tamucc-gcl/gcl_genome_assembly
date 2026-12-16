include { PANGENOME_STATS } from '../modules/pangenome_stats.nf'
include { PANGENOME_SHARING } from '../modules/pangenome_sharing.nf'
include { PANGENOME_SHARING_PLOTS } from '../modules/pangenome_sharing_plots.nf'
include { PANGENOME_SIMILARITY; PANGENOME_COMPARISON_PLOTS } from '../modules/pangenome_similarity.nf'
include { PANGENOME_NODE_COVERAGE; PANGENOME_REGIONAL } from '../modules/pangenome_regional.nf'
include { PANGENOME_REGIONAL_CONTEXT; PANGENOME_REGIONAL_PLOTS } from '../modules/pangenome_regional_plots.nf'
include { PANGENOME_ODGI_QC } from '../modules/pangenome_qc_reporting.nf'
include { PANGENOME_GROWTH_FIT } from '../modules/pangenome_growth_fit.nf'
include { PANGENOME_VARIABILITY; PANGENOME_QC_EXTENSION_PLOTS as VARIABILITY_PLOTS } from '../modules/pangenome_qc_extensions.nf'

/* Only validated CLIP handles enter biological statistics.
 * Identity grouping is audited before Panacus; ordination follows separately.
 */
workflow PANGENOME_ANALYSIS {
    take:
    ch_clip_stats_input
    ch_clip_sharing_input
    ch_eligibility_manifest
    main:
    ch_versions = Channel.empty()
    ch_report = Channel.empty()
    ch_summary = Channel.empty()
    ch_scope_tables = ch_clip_stats_input.map { taxid,gbz,og -> tuple(taxid,[]) }
    PANGENOME_STATS(ch_clip_stats_input)
    PANGENOME_ODGI_QC(ch_clip_stats_input.map { taxid,gbz,og -> tuple(taxid,og) })
    ch_versions = ch_versions.mix(PANGENOME_ODGI_QC.out.versions)
    if (params.pangenome_growth) {
        PANGENOME_SHARING(ch_clip_sharing_input,
            file("${projectDir}/py_scripts/pangenome_sharing.py", checkIfExists: true))
        ch_versions = ch_versions.mix(PANGENOME_SHARING.out.versions)
        ch_report = PANGENOME_SHARING.out.report
        ch_summary = PANGENOME_SHARING.out.summary
        PANGENOME_VARIABILITY(ch_clip_sharing_input.join(PANGENOME_SHARING.out.files)
            .map { taxid,gfa,identities,tables -> tuple(taxid,gfa,tables) },
            ['pangenome_variability.py','pangenome_sharing.py','pangenome_growth_fit.py'].collect {
                file("${projectDir}/py_scripts/${it}",checkIfExists:true) })
        VARIABILITY_PLOTS(PANGENOME_VARIABILITY.out.tables.map { taxid,tables -> tuple(taxid,'variability',tables) },
            file("${projectDir}/r_scripts/pangenome_qc_extensions.R",checkIfExists:true))
        ch_report = ch_report.mix(VARIABILITY_PLOTS.out.report)
        ch_versions = ch_versions.mix(PANGENOME_VARIABILITY.out.versions,VARIABILITY_PLOTS.out.versions)
        PANGENOME_GROWTH_FIT(PANGENOME_SHARING.out.files,
            ['pangenome_growth_fit.py','pangenome_sharing.py'].collect { file("${projectDir}/py_scripts/${it}",checkIfExists:true) })
        ch_report = ch_report.mix(PANGENOME_GROWTH_FIT.out.report)
        ch_plot_tables=PANGENOME_SHARING.out.files.join(PANGENOME_GROWTH_FIT.out.tables)
            .map { taxid,sharing,model -> tuple(taxid,(sharing instanceof Collection ? sharing : [sharing]) +
                (model instanceof Collection ? model : [model])) }
        PANGENOME_SHARING_PLOTS(ch_plot_tables,
            file("${projectDir}/r_scripts/pangenome_sharing_plots.R", checkIfExists: true))
        ch_versions = ch_versions.mix(PANGENOME_SHARING_PLOTS.out.versions)
        ch_report = ch_report.mix(PANGENOME_SHARING_PLOTS.out.report)
        ch_regional_input = ch_clip_sharing_input.join(PANGENOME_SHARING.out.files)
            .map { taxid, gfa, identities, products ->
                def files = products instanceof Collection ? products : [products]
                def groups = files.find { it.name == 'haplotype.groups.tsv' }
                def hist = files.find { it.name == 'haplotype.hist.tsv' }
                if (!groups || !hist) error 'Missing audited sharing inputs for regional attribution'
                tuple(taxid, gfa, groups, hist)
            }
        PANGENOME_NODE_COVERAGE(ch_regional_input.map { taxid, gfa, groups, hist -> tuple(taxid, gfa, groups) })
        PANGENOME_REGIONAL(ch_regional_input.join(PANGENOME_NODE_COVERAGE.out.coverage),
            file("${projectDir}/py_scripts/pangenome_regional.py", checkIfExists: true),
            file("${projectDir}/py_scripts/pangenome_regional_check.py", checkIfExists: true))
        ch_versions = ch_versions.mix(PANGENOME_NODE_COVERAGE.out.versions)
        ch_scope_tables = PANGENOME_SHARING.out.files.join(PANGENOME_REGIONAL.out.coverage)
            .map { taxid,tables,coverage -> tuple(taxid,(tables instanceof Collection ? tables : [tables])+[coverage]) }
        ch_report = ch_report.mix(PANGENOME_REGIONAL.out.report)
        PANGENOME_REGIONAL_CONTEXT(PANGENOME_REGIONAL.out.sharing.combine(ch_eligibility_manifest),
            file("${projectDir}/py_scripts/pangenome_regional_context.py", checkIfExists: true))
        PANGENOME_REGIONAL_PLOTS(PANGENOME_REGIONAL.out.sharing.join(PANGENOME_REGIONAL_CONTEXT.out.context),
            file("${projectDir}/r_scripts/pangenome_regional_plots.R", checkIfExists: true))
        ch_report = ch_report.mix(PANGENOME_REGIONAL_PLOTS.out.report)
        ch_versions = ch_versions.mix(PANGENOME_REGIONAL_PLOTS.out.versions)
        if (params.pangenome_popstruct) {
            ch_similarity_input = ch_clip_sharing_input.join(PANGENOME_SHARING.out.files)
                .map { taxid, gfa, identities, products ->
                    def files = products instanceof Collection ? products : [products]
                    def groups = files.find { it.name == 'haplotype.groups.tsv' }
                    if (!groups) error 'Missing audited haplotype groups for similarity'
                    tuple(taxid, gfa, identities, groups)
                }
            PANGENOME_SIMILARITY(ch_similarity_input)
            PANGENOME_COMPARISON_PLOTS(PANGENOME_SIMILARITY.out.matrix,
                file("${projectDir}/r_scripts/pangenome_comparison_plots.R", checkIfExists: true))
            ch_versions = ch_versions.mix(PANGENOME_SIMILARITY.out.versions)
                .mix(PANGENOME_COMPARISON_PLOTS.out.versions)
            ch_report = ch_report.mix(PANGENOME_COMPARISON_PLOTS.out.report)
        }
    }
    emit:
    stats = PANGENOME_STATS.out.vg_stats
    odgi_qc = PANGENOME_ODGI_QC.out.yaml.join(PANGENOME_ODGI_QC.out.provenance)
    scope_tables = ch_scope_tables
    sharing_tables = params.pangenome_growth ? PANGENOME_SHARING.out.files : Channel.empty()
    versions = ch_versions
    report = ch_report
    summary = ch_summary
}
