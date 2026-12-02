nextflow.enable.dsl=2
include { PANGENOME_COMPONENTS } from '../../modules/pangenome_components.nf'
workflow {
    if(!params.source || !params.baseline_qc || !params.taxid) error 'Supply --source, --baseline_qc and --taxid'
    def repo="${projectDir}/../.."
    def graph=file("${params.source}/pangenome/${params.taxid}",checkIfExists:true)
    def qc=file("${params.baseline_qc}/pangenome/${params.taxid}/qc",checkIfExists:true)
    def stats=qc.listFiles().findAll { it.name.endsWith('.odgi.stats.yaml') }
    if(stats.size()!=1) error 'Expected one accepted CLIP ODGI YAML'
    PANGENOME_COMPONENTS(Channel.of(tuple(params.taxid,file("${graph}/${params.taxid}.og",checkIfExists:true),stats[0],
        file("${qc}/graph_qc_provenance.tsv",checkIfExists:true))),
        Channel.of(tuple(params.taxid,file("${graph}/pangenome_identity.tsv",checkIfExists:true))),
        file("${repo}/py_scripts/pangenome_component_inputs.py",checkIfExists:true),
        ['pangenome_components.py','pangenome_regional.py','pangenome_build_qc.py'].collect { file("${repo}/py_scripts/${it}",checkIfExists:true) },
        file("${repo}/r_scripts/pangenome_components.R",checkIfExists:true))
}
