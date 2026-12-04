nextflow.enable.dsl=2
params.swave_inputs=null
params.swave_source=null
params.outdir='swave-pilot-results'

process SWAVE_KNOWN_INPUTS {
    cpus 1
    memory '2 GB'
    time '30m'
    scratch false
    errorStrategy 'terminate'
    conda 'conda-forge::python=3.11'
    publishDir "${params.outdir}/known",mode:'copy',saveAs:{it=='prepared' ? 'inputs' : it}
    input:
    path helper
    output:
    path 'prepared'
    script:
    """
    python3 '${helper}' fixtures --out prepared
    """
}

process SWAVE_REGION_INPUTS {
    cpus 1
    memory '8 GB'
    time '8h'
    scratch false
    errorStrategy 'terminate'
    conda 'conda-forge::python=3.11 bioconda::pysam=0.22.1'
    publishDir "${params.outdir}/real",mode:'copy',saveAs:{it=='prepared' ? 'inputs' : it}
    input:
    path manifest
    path graph
    path raw_vcf
    path raw_indexes
    path assemblies,stageAs:'assemblies/*'
    path helper
    path library
    output:
    path 'prepared'
    script:
    """
    python3 '${helper}' --manifest '${manifest}' --out prepared
    """
}

process SWAVE_NATIVE {
    tag "${kind}"
    cpus 8
    memory '16 GB'
    time '4h'
    maxForks 1
    scratch false
    errorStrategy 'terminate'
    conda "${projectDir}/../../environments/swave_pilot.yml"
    publishDir "${params.outdir}/${kind}",mode:'copy'
    input:
    tuple val(kind),path(prepared)
    path source
    path helper
    output:
    tuple val(kind),path('native')
    script:
    """
    export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0
    python3 '${helper}' run --source '${source}' --prepared '${prepared}' --out native --threads 1
    """
}

process SWAVE_REPORT {
    tag "${kind}"
    cpus 1
    memory '4 GB'
    time '1h'
    scratch false
    errorStrategy 'terminate'
    conda 'conda-forge::python=3.11 conda-forge::r-base=4.3.3 conda-forge::r-ggplot2=3.5.2 conda-forge::r-readr=2.1.5'
    publishDir "${params.outdir}/${kind}",mode:'copy'
    input:
    tuple val(kind),path(prepared),path(calls)
    path presenter
    path library
    path plotter
    output:
    tuple val(kind),path('report')
    script:
    """
    python3 '${presenter}' --prepared '${prepared}' --native '${calls}' --out report --kind '${kind}'
    Rscript '${plotter}' report
    """
}

workflow {
    if(!params.swave_inputs || !params.swave_source) error 'Supply configured --swave_inputs and --swave_source'
    def m=new groovy.json.JsonSlurper().parse(file(params.swave_inputs))
    def repo="${projectDir}/../.."
    def helper=file("${repo}/scripts/comparisons/swave_pilot.py",checkIfExists:true)
    SWAVE_KNOWN_INPUTS(helper)
    SWAVE_REGION_INPUTS(file(params.swave_inputs,checkIfExists:true),file(m.variant_gfa,checkIfExists:true),file(m.variants_raw,checkIfExists:true),
        m.variants_raw_index ? [file(m.variants_raw_index,checkIfExists:true)] : [],
        m.members.collect { file(it.fasta,checkIfExists:true) },file("${repo}/scripts/comparisons/prepare_swave_region.py"),helper)
    def prepared=SWAVE_KNOWN_INPUTS.out.map { tuple('known',it) }.mix(SWAVE_REGION_INPUTS.out.map { tuple('real',it) })
    SWAVE_NATIVE(prepared,file(params.swave_source,checkIfExists:true),helper)
    SWAVE_REPORT(prepared.join(SWAVE_NATIVE.out),file("${repo}/scripts/comparisons/swave_pilot_report.py"),helper,file("${repo}/r_scripts/swave_pilot.R"))
}
