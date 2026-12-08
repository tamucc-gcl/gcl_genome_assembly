process PANGENOME_SWAVE_REGION_INPUTS {
    cpus 1
    memory '128 GB'
    time '24h'
    scratch false
    errorStrategy 'terminate'
    conda 'conda-forge::python=3.11 bioconda::pysam=0.22.1'
    input:
    tuple val(taxid),path(manifest),path(graph),path(raw_vcf),path(raw_indexes),path(assemblies,stageAs:'assemblies/*'),path(ledger)
    path helper
    path library
    path validator
    output:
    tuple val(taxid),path('prepared')
    script:
    """
    python3 '${validator}' swave --manifest '${manifest}' --graph '${graph}' --vcf '${raw_vcf}' --ledger '${ledger}' --taxid '${taxid}'
    python3 '${helper}' --manifest '${manifest}' --out prepared --whole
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
    conda "${moduleDir}/../environments/swave_pilot.yml"
    input:
    tuple val(taxid),val(part),path(prepared),path(source)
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
    python3 '${presenter}' --prepared '${prepared}' --native calls --out report --kind whole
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
    graphs // taxid, current matched GREF GFA, raw VCF, index, identity ledger
    settings
    main:
    repo="${moduleDir}/.."
    helper=file("${repo}/py_scripts/swave_pilot.py",checkIfExists:true)
    manifests=Channel.fromList(settings).map { r ->
        def p=file(r.manifest,checkIfExists:true)
        def m=new groovy.json.JsonSlurper().parse(p)
        tuple(m.taxid.toString(),p,m.members.collect { file(it.fasta,checkIfExists:true) },file(r.source,checkIfExists:true))
    }.combine(graphs.toList().map { [rows:it] }).map { taxid,p,members,source,current ->
        if(!current.rows.any { it[0].toString()==taxid }) error "Swave species ${taxid} has no active current graph"
        tuple(taxid,p,members,source)
    }
    PANGENOME_SWAVE_REGION_INPUTS(graphs.combine(manifests,by:0).map { taxid,gfa,vcf,index,ledger,p,members,source -> tuple(taxid,p,gfa,vcf,index,members,ledger) },
        file("${repo}/py_scripts/prepare_swave_region.py"),helper,file("${repo}/py_scripts/pangenome_optional.py"))
    PANGENOME_SWAVE_NATIVE(PANGENOME_SWAVE_REGION_INPUTS.out.combine(manifests,by:0).flatMap { taxid,prepared,p,members,source ->
        def plan=new groovy.json.JsonSlurper().parseText(prepared.resolve('plan.json').text)
        plan.parts.keySet().sort().collect { part -> tuple(taxid,part,prepared.resolve(part),source) }
    },helper,file("${repo}/py_scripts/swave_chromosome.py"))
    PANGENOME_SWAVE_REPORT(PANGENOME_SWAVE_REGION_INPUTS.out.combine(PANGENOME_SWAVE_NATIVE.out.toList().map { [all:it] })
        .map { taxid,prepared,bundle -> tuple(taxid,prepared,bundle.all.findAll { it[0]==taxid }.collect { it[1] }.sort { it.name }) },
        file("${repo}/py_scripts/swave_pilot_report.py"),helper,file("${repo}/r_scripts/swave_summary.R"),file("${repo}/py_scripts/swave_summary.py"))
    emit:
    report=PANGENOME_SWAVE_REPORT.out.report
    versions=PANGENOME_SWAVE_REPORT.out.versions
}
