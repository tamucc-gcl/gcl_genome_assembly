nextflow.enable.dsl=2
include { PANGENOME_VARIABILITY; PANGENOME_RETAINED_QC; PANGENOME_NODE_DEGREE; PANGENOME_DEGREE_SUMMARY;
    PANGENOME_QC_EXTENSION_PLOTS as VARIABILITY_PLOTS;
    PANGENOME_QC_EXTENSION_PLOTS as RETAINED_PLOTS;
    PANGENOME_QC_EXTENSION_PLOTS as DEGREE_PLOTS } from '../../modules/pangenome_qc_extensions.nf'

workflow {
    if(!params.source || !params.baseline_qc || !params.taxid) error 'Supply --source, --baseline_qc and --taxid'
    def root=file("${params.source}/pangenome/${params.taxid}",checkIfExists:true)
    def repo="${projectDir}/../.."
    def sharing=file("${root}/sharing",checkIfExists:true).listFiles().findAll { it.isFile() }
    def gfa=file("${root}/${params.taxid}.gfa.gz",checkIfExists:true)
    def og=file("${root}/${params.taxid}.og",checkIfExists:true)
    def provenance=file("${params.baseline_qc}/pangenome/${params.taxid}/qc/graph_qc_provenance.tsv",checkIfExists:true)
    def plotter=file("${repo}/r_scripts/pangenome_qc_extensions.R",checkIfExists:true)
    def qc_helpers=['pangenome_qc_evidence.py','pangenome_source_audit.py','pangenome_sharing.py'].collect {
        file("${repo}/py_scripts/${it}",checkIfExists:true) }
    PANGENOME_VARIABILITY(Channel.of(tuple(params.taxid,gfa,sharing)),
        ['pangenome_variability.py','pangenome_sharing.py','pangenome_growth_fit.py'].collect {
            file("${repo}/py_scripts/${it}",checkIfExists:true) })
    VARIABILITY_PLOTS(PANGENOME_VARIABILITY.out.tables.map { id,tables -> tuple(id,'variability',tables) },plotter)
    PANGENOME_NODE_DEGREE(Channel.of(tuple(params.taxid,og,provenance)))
    PANGENOME_DEGREE_SUMMARY(PANGENOME_NODE_DEGREE.out.tables,qc_helpers)
    DEGREE_PLOTS(PANGENOME_DEGREE_SUMMARY.out.tables.map { id,tables -> tuple(id,'degree',tables) },plotter)
    def tables=['representation/full_clip_graph.tsv','regional/regional_coverage.tsv',
        'sharing/denominators.json','sharing/haplotype.hist.tsv','sharing/individual.hist.tsv'].collect {
            file("${root}/${it}",checkIfExists:true) }
    def gaf=file("${root}/${params.taxid}.gaf.gz")
    PANGENOME_RETAINED_QC(Channel.of(tuple(params.taxid,file("${root}/${params.taxid}.stats.tgz",checkIfExists:true),
        file("${root}/pangenome_identity.tsv",checkIfExists:true),tables,gaf.exists() ? [gaf] : [])),qc_helpers)
    RETAINED_PLOTS(PANGENOME_RETAINED_QC.out.tables.map { id,files -> tuple(id,'retained',files) },plotter)
}
