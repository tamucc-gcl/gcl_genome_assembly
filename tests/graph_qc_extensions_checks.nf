nextflow.enable.dsl=2
include { PANGENOME_VARIABILITY; PANGENOME_RETAINED_QC; PANGENOME_NODE_DEGREE; PANGENOME_DEGREE_SUMMARY;
    PANGENOME_QC_EXTENSION_PLOTS as VAR_PLOTS; PANGENOME_QC_EXTENSION_PLOTS as RET_PLOTS;
    PANGENOME_QC_EXTENSION_PLOTS as DEG_PLOTS } from '__REPO__/modules/pangenome_qc_extensions.nf'
workflow {
    def root=file(params.fixture)
    def helpers=['pangenome_qc_evidence.py','pangenome_source_audit.py','pangenome_sharing.py'].collect { file("__REPO__/py_scripts/${it}") }
    def plotter=file('__REPO__/r_scripts/pangenome_qc_extensions.R')
    def sharing=root.resolve('sharing').listFiles().findAll { it.isFile() }
    PANGENOME_VARIABILITY(Channel.of(tuple('1',root.resolve('g.gfa'),sharing)),
        ['pangenome_variability.py','pangenome_sharing.py','pangenome_growth_fit.py'].collect { file("__REPO__/py_scripts/${it}") })
    VAR_PLOTS(PANGENOME_VARIABILITY.out.tables.map { id,files -> tuple(id,'variability',files) },plotter)
    PANGENOME_NODE_DEGREE(Channel.of(tuple('1',root.resolve('input.og'),root.resolve('provenance.tsv'))))
    PANGENOME_DEGREE_SUMMARY(PANGENOME_NODE_DEGREE.out.tables,helpers)
    DEG_PLOTS(PANGENOME_DEGREE_SUMMARY.out.tables.map { id,files -> tuple(id,'degree',files) },plotter)
    def tables=['full_clip_graph.tsv','regional_coverage.tsv'].collect { root.resolve(it) }+
        ['denominators.json','haplotype.hist.tsv','individual.hist.tsv'].collect { root.resolve('sharing/'+it) }
    PANGENOME_RETAINED_QC(Channel.of(tuple('1',root.resolve('stats.tgz'),root.resolve('identities.tsv'),tables,[root.resolve('input.gaf')])),helpers)
    RET_PLOTS(PANGENOME_RETAINED_QC.out.tables.map { id,files -> tuple(id,'retained',files) },plotter)
}
