nextflow.enable.dsl=2
include { PANGENOME_SWAVE } from '../../modules/pangenome_swave.nf'

workflow {
    manifest=file(params.swave_inputs,checkIfExists:true)
    scope=new groovy.json.JsonSlurper().parseText(manifest.text)
    ledger=file(params.swave_ledger,checkIfExists:true)
    graph=Channel.of(tuple(scope.taxid.toString(),file(scope.variant_gfa,checkIfExists:true),
        file(scope.variants_raw,checkIfExists:true),scope.variants_raw_index ? file(scope.variants_raw_index,checkIfExists:true) : [],ledger))
    PANGENOME_SWAVE(graph,[[manifest:manifest.toString(),source:params.swave_source]])
}
