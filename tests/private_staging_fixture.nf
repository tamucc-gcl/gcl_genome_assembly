nextflow.enable.dsl=2
// Exercise the real module's Groovy-rendered shell, including its version printf.
include { BUILD_MERYL_DB } from '../modules/build_meryl_db.nf'
workflow { BUILD_MERYL_DB(Channel.value(tuple([id:'A'],file(params.reads,checkIfExists:true)))) }
