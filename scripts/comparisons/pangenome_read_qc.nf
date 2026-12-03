nextflow.enable.dsl=2
include { PANGENOME_READ_QC } from '../../modules/pangenome_read_qc.nf'
workflow {
    if(!params.source || !params.taxid) error 'Supply existing --source production output and --taxid'
    def repo="${projectDir}/../.."
    def directory="${params.source}/pangenome/${params.taxid}"
    def reads=params.reads_dir ?: "${params.source}/fastq/hifi"
    def hifi=Channel.fromPath("${reads}/*.fastq.gz",checkIfExists:false).map { p -> tuple([sample:p.name.replaceFirst(/[.]fastq[.]gz$/,'')],p) }
    def reuse=params.pangenome_read_qc_reuse ? file(params.pangenome_read_qc_reuse,checkIfExists:true) : file("${repo}/assets/NO_READ_QC_REUSE",checkIfExists:true)
    PANGENOME_READ_QC(Channel.of(tuple(params.taxid,file("${directory}/${params.taxid}.gbz",checkIfExists:true),
        file("${directory}/pangenome_identity.tsv",checkIfExists:true))),hifi,reuse,
        ['pangenome_read_qc.py','pangenome_read_alignments.py'].collect { file("${repo}/py_scripts/${it}",checkIfExists:true) },
        file("${repo}/r_scripts/pangenome_read_qc.R",checkIfExists:true))
}
