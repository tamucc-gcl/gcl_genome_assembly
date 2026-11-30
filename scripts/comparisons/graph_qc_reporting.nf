nextflow.enable.dsl=2
include { PANGENOME_ODGI_QC; PANGENOME_QC_REPORT } from '../../modules/pangenome_qc_reporting.nf'
include { PANGENOME_GROWTH_FIT } from '../../modules/pangenome_growth_fit.nf'
include { PANGENOME_SHARING_PLOTS } from '../../modules/pangenome_sharing_plots.nf'

workflow {
    if (!params.source || !params.taxid) error 'Supply --source (production output) and --taxid'
    def graph=file("${params.source}/pangenome/${params.taxid}",checkIfExists:true)
    def og=file("${graph}/${params.taxid}.og",checkIfExists:true)
    def stats=file("${graph}/variants/bcftools_stats.txt",checkIfExists:true)
    def sharing=file("${graph}/sharing",checkIfExists:true).listFiles().findAll { it.isFile() }
    if (!sharing) error 'No existing sharing tables; do not rerun graph construction to supply them'
    def repo="${projectDir}/../.."
    PANGENOME_ODGI_QC(Channel.of(tuple(params.taxid,og)))
    PANGENOME_QC_REPORT(PANGENOME_ODGI_QC.out.yaml.join(PANGENOME_ODGI_QC.out.provenance)
        .map { taxid,yaml,provenance -> tuple(taxid,yaml,provenance,stats) },
        file("${repo}/py_scripts/pangenome_qc_report.py",checkIfExists:true))
    PANGENOME_GROWTH_FIT(Channel.of(tuple(params.taxid,sharing)),
        ['pangenome_growth_fit.py','pangenome_sharing.py'].collect { file("${repo}/py_scripts/${it}",checkIfExists:true) })
    PANGENOME_SHARING_PLOTS(PANGENOME_GROWTH_FIT.out.tables.map { taxid,model ->
        tuple(taxid,sharing+(model instanceof Collection ? model : [model])) },
        file("${repo}/r_scripts/pangenome_sharing_plots.R",checkIfExists:true))
}
