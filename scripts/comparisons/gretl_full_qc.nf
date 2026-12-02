nextflow.enable.dsl=2
include { PANGENOME_GRETL } from '../../modules/pangenome_gretl.nf'
workflow {
    if(!params.source || !params.taxid) error 'Supply --source and --taxid'
    def root=file("${params.source}/pangenome/${params.taxid}",checkIfExists:true)
    PANGENOME_GRETL(Channel.of(tuple(params.taxid,file("${root}/${params.taxid}.og",checkIfExists:true),
        file("${root}/pangenome_identity.tsv",checkIfExists:true))),
        file("${projectDir}/../../py_scripts/pangenome_gretl.py",checkIfExists:true),
        file("${projectDir}/../../py_scripts/pangenome_gretl_report.py",checkIfExists:true),
        file("${projectDir}/../../r_scripts/pangenome_gretl.R",checkIfExists:true))
}
