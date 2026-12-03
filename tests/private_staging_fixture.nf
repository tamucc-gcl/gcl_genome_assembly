nextflow.enable.dsl=2
process COPY_TO_SCRATCH {
    executor 'local'
    cpus 1
    memory '1 GB'
    scratch '/tmp'
    stageInMode 'copy'
    input:
    path reads
    output:
    path 'proof.txt'
    script:
    """
    sha256sum ${reads} > proof.txt
    """
}
workflow { COPY_TO_SCRATCH(Channel.value(file(params.reads,checkIfExists:true))) }
