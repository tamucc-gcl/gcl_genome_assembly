process PANGENOME_SWAVE_SOURCE {
    cpus 1
    memory '2 GB'
    time '1h'
    conda 'conda-forge::python=3.12'
    input:
    val enabled
    path planner
    path helper
    path library
    output:
    path 'swave_source'
    script:
    """
    python3 '${planner}' fetch
    """
}

process PANGENOME_SWAVE_REGION_INPUTS {
    cpus 1
    memory '128 GB'
    time '24h'
    scratch false
    errorStrategy 'terminate'
    conda 'conda-forge::python=3.11 bioconda::pysam=0.22.1'
    input:
    tuple val(taxid),path(graph),path(raw_vcf),path(raw_indexes),path(ledger),val(records),path(assemblies,stageAs:'assemblies/*')
    path helper
    path library
    path planner
    path common
    output:
    tuple val(taxid),path('prepared')
    script:
    def data = groovy.json.JsonOutput.toJson([taxid:taxid,assemblies:records])
    def index = raw_indexes ? " --index '${raw_indexes}'" : ''
    """
    set -euo pipefail
    cat > cohort.json <<'JSON'
    ${data}
    JSON
    python3 '${planner}' inputs --spec cohort.json --graph '${graph}' --vcf '${raw_vcf}' --ledger '${ledger}'${index}
    python3 '${helper}' --manifest inputs.json --out prepared
    """
}

process PANGENOME_SWAVE_NATIVE {
    tag "${taxid}:${part}"
    cpus 8
    memory '32 GB'
    time '24h'
    maxForks 8
    scratch false
    errorStrategy 'terminate'
    conda "${moduleDir}/../environments/swave.yml"
    input:
    tuple val(taxid),val(part),path(prepared),path(assemblies,stageAs:'assemblies/*'),path(source)
    path helper
    path runner
    output:
    tuple val(taxid),path("calls_${part}")
    script:
    """
    export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0
    python3 '${runner}' --source '${source}' --prepared '${prepared}' --out calls_${part} --threads ${task.cpus}
    """
}

process PANGENOME_SWAVE_REPORT {
    publishDir "${params.outdir}/pangenome/${taxid}/variants/swave",mode:params.publish_dir_mode,
        pattern:'report/*',saveAs:{it.replaceFirst('^report/','')}
    tag "${taxid}"
    cpus 1
    memory '4 GB'
    time '1h'
    scratch false
    errorStrategy 'terminate'
    conda 'conda-forge::python=3.11 conda-forge::r-base=4.3.3 conda-forge::r-ggplot2=3.5.2 conda-forge::r-readr=2.1.5'
    input:
    tuple val(taxid),path(prepared),path(calls,stageAs:"calls/*")
    path presenter
    path library
    path plotter
    path summary
    output:
    tuple val(taxid),path('report/swave_pilot_report.md'),emit:report
    tuple val(taxid),path('report/*'),emit:files
    path 'report/swave_versions.tsv',emit:versions
    script:
    """
    python3 '${presenter}' --prepared '${prepared}' --native calls --out report
    python3 '${summary}' --source report --prepared '${prepared}' --out report
    Rscript '${plotter}' report
    python3 - <<'PY'
    import csv,json
    m=json.load(open('report/native_run.json'))
    if not m: m=dict.fromkeys(['source_revision','python','torch','numpy','pysam','opencv','matplotlib'],'not_run')
    with open('report/swave_versions.tsv','w',newline='') as f:
        w=csv.writer(f,delimiter='\\t',lineterminator='\\n');w.writerow(['process','tool','version'])
        w.writerow(['PANGENOME_SWAVE','swave',m['source_revision']])
        for tool in ['python','torch','numpy','pysam','opencv','matplotlib']:
            w.writerow(['PANGENOME_SWAVE',tool,m[tool]])
    PY
    """
}

workflow PANGENOME_SWAVE {
    take:
    graphs // taxid, GREF GFA, raw VCF, optional index, audit ledger, member records, FASTAs
    main:
    repo = "${moduleDir}/.."
    helper = file("${repo}/py_scripts/swave_runtime.py",checkIfExists:true)
    planner = file("${repo}/py_scripts/prepare_swave_inputs.py",checkIfExists:true)
    library = file("${repo}/py_scripts/pangenome_optional.py",checkIfExists:true)
    PANGENOME_SWAVE_REGION_INPUTS(graphs,
        file("${repo}/py_scripts/prepare_swave_region.py"),helper,planner,library)
    parts = PANGENOME_SWAVE_REGION_INPUTS.out.join(graphs)
        .flatMap { taxid,prepared,graph,raw,index,ledger,records,fastas ->
            def plan = new groovy.json.JsonSlurper().parseText(prepared.resolve('plan.json').text)
            plan.parts.keySet().sort().collect { part -> tuple(taxid,part,prepared.resolve(part),fastas) }
        }
    PANGENOME_SWAVE_SOURCE(parts.map { row -> true }.unique(),planner,helper,library)
    PANGENOME_SWAVE_NATIVE(parts.combine(PANGENOME_SWAVE_SOURCE.out),
        helper,file("${repo}/py_scripts/swave_chromosome.py"))
    PANGENOME_SWAVE_REPORT(PANGENOME_SWAVE_REGION_INPUTS.out.combine(PANGENOME_SWAVE_NATIVE.out.toList().map { [all:it] })
        .map { taxid,prepared,bundle -> tuple(taxid,prepared,bundle.all.findAll { it[0]==taxid }.collect { it[1] }.sort { it.name }) },
        file("${repo}/py_scripts/swave_report.py"),helper,file("${repo}/r_scripts/swave_summary.R"),file("${repo}/py_scripts/swave_summary.py"))
    emit:
    report=PANGENOME_SWAVE_REPORT.out.report
    versions=PANGENOME_SWAVE_REPORT.out.versions
}
