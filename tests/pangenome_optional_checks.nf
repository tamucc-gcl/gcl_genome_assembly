nextflow.enable.dsl=2
include { PANGENOME_PRIVATE_EVIDENCE } from '../modules/pangenome_private_evidence.nf'
include { PANGENOME_SWAVE } from '../modules/pangenome_swave.nf'
include { PANGENOME_PANGROWTH } from '../modules/pangenome_pangrowth.nf'
include { MAIN_REPORTING } from '../workflows/main_report.nf'
include { PANGENOME } from '../workflows/pangenome.nf' // Parse the normal production wiring too.
include { RUN_PROVENANCE } from '../workflows/run_provenance.nf'

workflow {
    def root=file(params.integration_test_root)
    def privateManifest=file("${root}/private/inputs.json")
    def pm=new groovy.json.JsonSlurper().parse(privateManifest)
    def sm=new groovy.json.JsonSlurper().parse(file("${root}/swave/inputs.json"))
    // Two focal consumers on the same species prove keyed grouping/publication.
    PANGENOME_PRIVATE_EVIDENCE(Channel.of(tuple('1',file(pm.gfa),file(pm.ledger))),
        Channel.of(tuple('1',['haplotype.hist.tsv','individual.hist.tsv'].collect { file("${pm.sharing}/${it}") })),
        ['A','B'].collect { [manifest:"${root}/private/${it}.json"] })
    PANGENOME_SWAVE(Channel.of(tuple('1',file(sm.variant_gfa),file(sm.variants_raw),file(sm.variants_raw_index),file("${root}/swave/ledger.tsv"))),
        [[manifest:"${root}/swave/inputs.json",source:params.integration_test_swave_source]])
    def pg="${root}/pangrowth"
    PANGENOME_PANGROWTH(Channel.of(tuple('1',file("${pg}/source/pangenome/1/1.og"),file("${pg}/source/pangenome/1/pangenome_identity.tsv"),file("${pg}/gretl/pangenome/1/qc/gretl/expected.json"))),
        Channel.of(tuple('1',['denominators.json','haplotype.growth.tsv','individual.growth.tsv','haplotype.groups.tsv','individual.groups.tsv'].collect { file("${pg}/source/pangenome/1/sharing/${it}") })))
    graph=PANGENOME_PRIVATE_EVIDENCE.out.report.mix(PANGENOME_SWAVE.out.report,PANGENOME_PANGROWTH.out.report)
    def no=file("${projectDir}/../assets/NO_REPORT_INPUT")
    def fixtures=file("${root}/report/main-report-fixtures")
    version_sources=PANGENOME_PRIVATE_EVIDENCE.out.versions
        .mix(PANGENOME_SWAVE.out.versions,PANGENOME_PANGROWTH.out.versions,
            Channel.of(['gretl_versions.tsv','plot_versions.tsv','prepare_versions.tsv'].collect { file("${fixtures}/${it}") }))
    RUN_PROVENANCE(version_sources)
    ch_empty=Channel.empty()
    MAIN_REPORTING(Channel.value(file("${fixtures}/eligibility.json")),Channel.value([[sample:'sample',status:'accepted',expected:2,reason:'Fixture']]),
        Channel.fromList(['hap1','hap2'].collect { tuple([id:'sample_'+it],file("${fixtures}/sample_${it}.name_map.tsv")) }),ch_empty,ch_empty,
        Channel.value(no),Channel.value([no]),graph,ch_empty,ch_empty,ch_empty,ch_empty,ch_empty,ch_empty,ch_empty,ch_empty,ch_empty,ch_empty,ch_empty,ch_empty,
        Channel.value([[sample:'sample',hifi:true,hic:false,shortread:false]]),ch_empty,RUN_PROVENANCE.out.files,ch_empty,ch_empty)
    MAIN_REPORTING.out.report.view { p ->
        hub=file("${p.parent}/reports/main/pangenome_1.md").text
        assert hub.contains('Completed; all eligible top-level sites')
        assert hub.contains('Completed for sampled windows')
        assert hub.count('private/cohort_support.png')==1
        assert hub.contains('Completed; whole-CLIP k-mers')
        assert hub.contains('variants/swave/native_calls.png')
        assert hub.contains('variants/swave/sv_lengths.png')
        assert hub.contains('variants/swave/sv_density.png')
        assert p.text.contains('variants/swave/sv_density.png')
        assert hub.contains('private/A/assembly_recovery.png') && hub.contains('private/B/assembly_recovery.png')
        assert hub.contains('pangrowth/report/growth_comparison.png')
        'PASS: native optional consumers and actual main-report collector'
    }
}
