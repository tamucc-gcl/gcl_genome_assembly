include { PANGENOME_CONSTRUCTION } from './pangenome_construction.nf'
include { PANGENOME_ANALYSIS } from './pangenome_analysis.nf'
include { PANGENOME_VARIANT_AUDIT } from '../modules/pangenome_variant_audit.nf'
include { PANGENOME_BUILD_QC } from '../modules/pangenome_build_qc.nf'
include { PANGENOME_SOURCE_AUDIT } from '../modules/pangenome_source_audit.nf'
include { PANGENOME_QC_REPORT } from '../modules/pangenome_qc_reporting.nf'
include { PANGENOME_GRETL } from '../modules/pangenome_gretl.nf'
include { PANGENOME_COMPONENTS } from '../modules/pangenome_components.nf'
include { PANGENOME_READ_QC } from '../modules/pangenome_read_qc.nf'
include { PANGENOME_PRIVATE_EVIDENCE } from '../modules/pangenome_private_evidence.nf'
include { PANGENOME_SWAVE } from '../modules/pangenome_swave.nf'
include { PANGENOME_PANGROWTH } from '../modules/pangenome_pangrowth.nf'
include { PANGENOME_RETAINED_QC; PANGENOME_NODE_DEGREE; PANGENOME_DEGREE_SUMMARY;
    PANGENOME_QC_EXTENSION_PLOTS as RETAINED_QC_PLOTS;
    PANGENOME_QC_EXTENSION_PLOTS as DEGREE_PLOTS } from '../modules/pangenome_qc_extensions.nf'

/* Species selection is owned by the always-on assembly eligibility audit. */
workflow PANGENOME {
    take:
    ch_eligibility_manifest
    ch_hifi
    main:
    ch_versions = Channel.empty()
    ch_report = Channel.empty()
    ch_summary = Channel.empty()
    ch_manifest = Channel.empty()
    if (params.run_pangenome) {
        if (params.pangenome_gref != true || params.pangenome_gref_source != 'clip')
            error 'The default graph contract requires pangenome_gref=true and pangenome_gref_source=clip'
        if (params.pangenome_grefl != null)
            error 'Allele-clustered GREF is outside the standard catalog contract; leave pangenome_grefl unset'
        ch_cohorts = ch_eligibility_manifest.flatMap { manifest ->
            def data = new groovy.json.JsonSlurper().parseText(manifest.text)
            data.cohorts.findAll { it.ready }.collect { cohort ->
                tuple(cohort.taxid, cohort.reference_name,
                    cohort.members.collect { it.graph_name },
                    cohort.members.collect { file(it.fasta, checkIfExists: true) },
                    cohort.reference_contigs,
                    cohort + [min_individuals: data.settings.min_individuals])
            }
        }
        PANGENOME_CONSTRUCTION(ch_cohorts)
        ch_versions = PANGENOME_CONSTRUCTION.out.versions
        ch_report = PANGENOME_CONSTRUCTION.out.report
        if (!params.pangenome_validate_only) {
            if(params.pangenome_private_evidence && !params.pangenome_growth)
                error 'Private evidence requires accepted pangenome_growth membership tables'
            if(params.pangenome_pangrowth && (!params.pangenome_growth || !params.pangenome_gretl))
                error 'Pangrowth requires accepted growth tables and Gretl scope accounting'
            def optional=[private:[],swave:[]]
            if((params.pangenome_private_evidence || params.pangenome_swave) && params.pangenome_optional_inputs)
                optional=new groovy.json.JsonSlurper().parse(file(params.pangenome_optional_inputs,checkIfExists:true))
            if(params.pangenome_private_evidence && !optional.private) error 'Configure private manifests in --pangenome_optional_inputs'
            if(params.pangenome_swave && !optional.swave) error 'Configure Swave manifests/source in --pangenome_optional_inputs'
            def privateKeys=[]
            (params.pangenome_private_evidence ? (optional.private ?: []) : []).each { r ->
                def m=new groovy.json.JsonSlurper().parse(file(r.manifest,checkIfExists:true))
                if(!(m.taxid.toString()==~ /[0-9]+/) || !(m.focal==~ /[A-Za-z0-9_.-]+/)) error 'Unsafe optional private scope identity'
                privateKeys.add(m.taxid.toString()+'__'+m.focal)
            }
            if(privateKeys.size()!=privateKeys.unique(false).size()) error 'Duplicate private focal scope'
            def swaveKeys=(params.pangenome_swave ? (optional.swave ?: []) : []).collect { r -> new groovy.json.JsonSlurper().parse(file(r.manifest,checkIfExists:true)).taxid.toString() }
            if(swaveKeys.any { !(it==~ /[0-9]+/) } || swaveKeys.size()!=swaveKeys.unique(false).size()) error 'Swave requires one Swave manifest per species'
            PANGENOME_ANALYSIS(PANGENOME_CONSTRUCTION.out.clip_stats_input,
                PANGENOME_CONSTRUCTION.out.clip_sharing_input, ch_eligibility_manifest)
            ch_report = ch_report.mix(PANGENOME_ANALYSIS.out.report)
            ch_gretl_versions = Channel.empty()
            if(params.pangenome_gretl) {
                PANGENOME_GRETL(PANGENOME_CONSTRUCTION.out.clip_stats_input.join(PANGENOME_CONSTRUCTION.out.identities)
                    .map { taxid,gbz,og,identities -> tuple(taxid,og,identities) },
                    file("${projectDir}/py_scripts/pangenome_gretl.py",checkIfExists:true),
                    file("${projectDir}/py_scripts/pangenome_gretl_report.py",checkIfExists:true),
                    file("${projectDir}/r_scripts/pangenome_gretl.R",checkIfExists:true))
                ch_report=ch_report.mix(PANGENOME_GRETL.out.report)
                ch_gretl_versions=PANGENOME_GRETL.out.versions
            }
            ch_summary = PANGENOME_ANALYSIS.out.summary
            ch_optional_versions=Channel.empty()
            if(params.pangenome_private_evidence) {
                PANGENOME_PRIVATE_EVIDENCE(PANGENOME_CONSTRUCTION.out.clip_sharing_input,
                    PANGENOME_ANALYSIS.out.sharing_tables,optional.private)
                ch_report=ch_report.mix(PANGENOME_PRIVATE_EVIDENCE.out.report)
                ch_optional_versions=ch_optional_versions.mix(PANGENOME_PRIVATE_EVIDENCE.out.versions)
            }
            if(params.pangenome_swave) {
                PANGENOME_SWAVE(PANGENOME_CONSTRUCTION.out.swave_input.map { taxid,files,ledger ->
                    if(files.any { it==null }) error 'Swave needs the matched GREF raw VCF/index and GFA; normalized VCF is unsupported'
                    tuple(taxid,files[0],files[1],files[2],ledger) },optional.swave)
                ch_report=ch_report.mix(PANGENOME_SWAVE.out.report)
                ch_optional_versions=ch_optional_versions.mix(PANGENOME_SWAVE.out.versions)
            }
            if(params.pangenome_pangrowth) {
                PANGENOME_PANGROWTH(PANGENOME_CONSTRUCTION.out.clip_stats_input.join(PANGENOME_CONSTRUCTION.out.identities)
                    .join(PANGENOME_GRETL.out.files).map { taxid,gbz,og,ledger,files ->
                        tuple(taxid,og,ledger,files.find { it.name=='expected.json' }) },PANGENOME_ANALYSIS.out.sharing_tables)
                ch_report=ch_report.mix(PANGENOME_PANGROWTH.out.report)
                ch_optional_versions=ch_optional_versions.mix(PANGENOME_PANGROWTH.out.versions)
            }
            PANGENOME_VARIANT_AUDIT(PANGENOME_CONSTRUCTION.out.variant_input,
                file("${projectDir}/py_scripts/pangenome_variant_audit.py", checkIfExists: true))
            ch_report = ch_report.mix(PANGENOME_VARIANT_AUDIT.out.report)
            PANGENOME_QC_REPORT(PANGENOME_ANALYSIS.out.odgi_qc
                .join(PANGENOME_VARIANT_AUDIT.out.files.map { taxid, products ->
                    def files = products instanceof Collection ? products : [products]
                    tuple(taxid,files.find { it.name=='bcftools_stats.txt' })
                }), file("${projectDir}/py_scripts/pangenome_qc_report.py",checkIfExists:true))
            ch_report = ch_report.mix(PANGENOME_QC_REPORT.out.report)
            ch_summary = ch_summary.mix(PANGENOME_QC_REPORT.out.files.flatMap { taxid,products ->
                def files=products instanceof Collection ? products : [products]
                files.findAll { it.name in ['graph_qc_summary.tsv','graph_qc_provenance.tsv'] }.collect { tuple(taxid,it) }
            })
            PANGENOME_COMPONENTS(PANGENOME_CONSTRUCTION.out.clip_stats_input
                .join(PANGENOME_ANALYSIS.out.odgi_qc)
                .map { taxid,gbz,og,yaml,provenance -> tuple(taxid,og,yaml,provenance) },
                PANGENOME_CONSTRUCTION.out.identities,
                file("${projectDir}/py_scripts/pangenome_component_inputs.py",checkIfExists:true),
                ['pangenome_components.py','pangenome_regional.py','pangenome_build_qc.py'].collect {
                    file("${projectDir}/py_scripts/${it}",checkIfExists:true) },
                file("${projectDir}/r_scripts/pangenome_components.R",checkIfExists:true))
            ch_report=ch_report.mix(PANGENOME_COMPONENTS.out.report)
            ch_read_qc_versions=Channel.empty()
            if(params.pangenome_read_qc) {
                PANGENOME_READ_QC(PANGENOME_CONSTRUCTION.out.clip_stats_input.join(PANGENOME_CONSTRUCTION.out.identities)
                    .map { taxid,gbz,og,ledger -> tuple(taxid,gbz,ledger) },ch_hifi,
                    params.pangenome_read_qc_reuse ? file(params.pangenome_read_qc_reuse,checkIfExists:true) : file("${projectDir}/assets/NO_READ_QC_REUSE",checkIfExists:true),
                    ['pangenome_read_qc.py','pangenome_read_alignments.py'].collect { file("${projectDir}/py_scripts/${it}",checkIfExists:true) },
                    file("${projectDir}/r_scripts/pangenome_read_qc.R",checkIfExists:true))
                ch_report=ch_report.mix(PANGENOME_READ_QC.out.report,PANGENOME_READ_QC.out.files.flatMap { taxid,files ->
                    [files].flatten().findAll { it.name=='read_qc_cohort.tsv' }.collect { tuple(taxid,it) }
                })
                ch_read_qc_versions=PANGENOME_READ_QC.out.versions
            }
            qc_helpers=['pangenome_qc_evidence.py','pangenome_source_audit.py','pangenome_sharing.py'].collect {
                file("${projectDir}/py_scripts/${it}",checkIfExists:true) }
            qc_plotter=file("${projectDir}/r_scripts/pangenome_qc_extensions.R",checkIfExists:true)
            PANGENOME_NODE_DEGREE(PANGENOME_CONSTRUCTION.out.clip_stats_input
                .join(PANGENOME_ANALYSIS.out.odgi_qc)
                .map { taxid,gbz,og,yaml,provenance -> tuple(taxid,og,provenance) })
            PANGENOME_DEGREE_SUMMARY(PANGENOME_NODE_DEGREE.out.tables,qc_helpers)
            DEGREE_PLOTS(PANGENOME_DEGREE_SUMMARY.out.tables.map { taxid,tables -> tuple(taxid,'degree',tables) },qc_plotter)
            ch_report=ch_report.mix(DEGREE_PLOTS.out.report)
            PANGENOME_BUILD_QC(PANGENOME_CONSTRUCTION.out.support_qc
                .join(PANGENOME_ANALYSIS.out.stats)
                .join(PANGENOME_CONSTRUCTION.out.identities)
                .map { taxid, bundle, full, versions, stats, identities ->
                    tuple(taxid, bundle, full, stats, identities, versions)
                },
                file("${projectDir}/py_scripts/pangenome_build_qc.py", checkIfExists: true))
            ch_report = ch_report.mix(PANGENOME_BUILD_QC.out.report)
            ch_retained_plot_versions = Channel.empty()
            if(params.pangenome_growth) {
                PANGENOME_RETAINED_QC(PANGENOME_BUILD_QC.out.files
                    .join(PANGENOME_ANALYSIS.out.scope_tables).join(PANGENOME_CONSTRUCTION.out.support_qc)
                    .join(PANGENOME_CONSTRUCTION.out.identities).join(PANGENOME_CONSTRUCTION.out.source_evidence)
                    .map { taxid,representation,sharing,bundle,full,versions,identities,mappings,evidence ->
                        def tables=(representation instanceof Collection ? representation : [representation]) +
                            (sharing instanceof Collection ? sharing : [sharing])
                        def names=['full_clip_graph.tsv','denominators.json','haplotype.hist.tsv','individual.hist.tsv','regional_coverage.tsv']
                        tuple(taxid,bundle,identities,tables.findAll { it.name in names },
                            mappings.findAll { it.name.endsWith('.gaf.gz') || it.name.endsWith('.gaf') })
                    },qc_helpers)
                RETAINED_QC_PLOTS(PANGENOME_RETAINED_QC.out.tables.map { taxid,tables -> tuple(taxid,'retained',tables) },qc_plotter)
                ch_report=ch_report.mix(RETAINED_QC_PLOTS.out.report)
                ch_retained_plot_versions = RETAINED_QC_PLOTS.out.versions
            }
            ch_source_inputs = ch_eligibility_manifest.flatMap { manifest ->
                def data = new groovy.json.JsonSlurper().parseText(manifest.text)
                data.cohorts.findAll { it.ready }.collect { cohort ->
                    def members = cohort.members.collect { member -> data.assemblies.find { it.id == member.id } }
                    def indexes = members.collect { file(it.fai, checkIfExists: true) }
                    def specs = members.withIndex().collect { member, i ->
                        [id: member.id, fai: indexes[i].name,
                         chromosomes: member.chromosome_scale ? member.reference_contigs : []]
                    }
                    tuple(cohort.taxid, indexes, specs)
                }
            }
            ch_source_mappings = PANGENOME_CONSTRUCTION.out.source_evidence
            PANGENOME_SOURCE_AUDIT(PANGENOME_BUILD_QC.out.files
                .map { taxid, files -> tuple(taxid, files.find { it.name == 'full_clip_sequence_paths.tsv' }) }
                .join(PANGENOME_CONSTRUCTION.out.identities).join(ch_source_inputs).join(ch_source_mappings)
                .map { taxid, paths, identities, indexes, specs, mappings, evidence ->
                    tuple(taxid, identities, paths, indexes, specs, mappings, evidence)
                }, file("${projectDir}/py_scripts/pangenome_source_audit.py", checkIfExists: true))
            ch_report = ch_report.mix(PANGENOME_SOURCE_AUDIT.out.report)
            ch_summary = ch_summary.mix(PANGENOME_SOURCE_AUDIT.out.files.flatMap { taxid,files ->
                ['source_sequences.tsv','source_audit.json'].collect { name ->
                    def source=files.find { it.name==name }
                    if (!source) error "Missing graph review source: ${name}"
                    tuple(taxid,source)
                }
            })
            // The legacy construction `cactus --version` row reports Toil, not Cactus.
            // Keep it in the build provenance but use the separately captured versions here.
            ch_versions = PANGENOME_ANALYSIS.out.versions.mix(PANGENOME_VARIANT_AUDIT.out.versions,
                                                           PANGENOME_BUILD_QC.out.versions,
                                                           PANGENOME_QC_REPORT.out.versions,
                                                           PANGENOME_NODE_DEGREE.out.versions,DEGREE_PLOTS.out.versions,
                                                           ch_retained_plot_versions,ch_gretl_versions,PANGENOME_COMPONENTS.out.versions,ch_read_qc_versions,ch_optional_versions)
        }
        ch_manifest = PANGENOME_CONSTRUCTION.out.manifest
    }
    emit:
    report = ch_report
    summary = ch_summary
    manifest = ch_manifest
    versions = ch_versions
}
