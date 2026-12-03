process PANGENOME_READ_PLAN {
    tag "${taxid}"
    cpus 1
    memory '4 GB'
    time '2h'
    conda 'conda-forge::python=3.11'
    input:
    tuple val(taxid),path(gbz),path(ledger),val(sources),path(source_files,stageAs:'sources/read??/*')
    path(reuse)
    path(helpers)
    output:
    tuple val(taxid),path('plan'),emit:files
    script:
    def json=groovy.json.JsonOutput.toJson(sources)
    """
    cat > sources.json <<'JSON'
    ${json}
    JSON
    python3 pangenome_read_qc.py plan --taxid '${taxid}' --gbz '${gbz}' --ledger '${ledger}' --sources sources.json \\
        --reuse '${reuse}' --count ${params.pangenome_read_qc_count} --seed '${params.pangenome_read_qc_seed}' \\
        --mapper '${params.pangenome_read_qc_mapper}' --out plan
    """
}

process PANGENOME_READ_INDEX {
    tag "${taxid}"
    cpus { reusing ? 1 : params.pangenome_read_qc_index_cpus as int }
    memory { reusing ? '4 GB' : params.pangenome_read_qc_index_memory }
    time '24h'
    scratch false
    errorStrategy 'terminate'
    conda 'bioconda::vg=1.76.1 conda-forge::python=3.11'
    input:
    tuple val(taxid),path(gbz),path(plan),val(reusing)
    path(helpers)
    output:
    tuple val(taxid),path('bundle'),emit:files
    script:
    def target=Math.max(1,(task.memory.toGiga()*0.85) as int)
    """
    python3 pangenome_read_qc.py index --gbz '${gbz}' --scope '${plan}/read_qc_scope.json' \\
        --threads ${task.cpus} --target-mem '${target}G' --out bundle
    """
}

process PANGENOME_READ_REFERENCE {
    tag "${taxid}"
    cpus 1
    memory '24 GB'
    time '8h'
    conda 'conda-forge::python=3.11 conda-forge::numpy=1.26.4'
    input:
    tuple val(taxid),path(bundle),path(ledger),val(digest)
    path(helpers)
    output:
    tuple val(taxid),path('reference'),emit:files
    script:
    """
    python3 pangenome_read_qc.py annotate --gfa '${bundle}/graph.gfa' --ledger '${ledger}' --gbz-sha256 '${digest}' --out reference
    """
}

process PANGENOME_READ_SAMPLE {
    tag "${taxid}:${sample}"
    cpus 1
    memory '4 GB'
    time '12h'
    conda 'conda-forge::python=3.11'
    input:
    tuple val(taxid),val(sample),path(reads),val(prior)
    path(helpers)
    output:
    tuple val(taxid),val(sample),path('sampled'),emit:files
    script:
    def reuse=prior ? "--reuse '${prior}'" : ''
    """
    python3 pangenome_read_qc.py sample --sample '${sample}' --reads '${reads}' --count ${params.pangenome_read_qc_count} \\
        --seed '${params.pangenome_read_qc_seed}' ${reuse} --out sampled
    """
}

process PANGENOME_READ_ALIGN {
    tag "${taxid}:${sample}:${params.pangenome_read_qc_mapper}"
    cpus { reusing ? 1 : params.pangenome_read_qc_cpus as int }
    memory { reusing ? '4 GB' : params.pangenome_read_qc_mapper=='giraffe' ? params.pangenome_read_qc_memory : params.pangenome_read_qc_graphaligner_memory }
    time '24h'
    maxForks (params.pangenome_read_qc_max_forks as int)
    scratch false
    errorStrategy 'terminate'
    conda { params.pangenome_read_qc_mapper=='giraffe' ? 'bioconda::vg=1.76.1 conda-forge::python=3.11' : 'bioconda::graphaligner=1.0.20 conda-forge::python=3.11' }
    input:
    tuple val(taxid),val(sample),path(reads),path(bundle),path(plan),val(reusing)
    path(helpers)
    output:
    tuple val(taxid),val(sample),path('alignment'),emit:files
    script:
    """
    python3 pangenome_read_qc.py align --sample '${sample}' --reads '${reads}' --bundle '${bundle}' \\
        --scope '${plan}/read_qc_scope.json' --threads ${task.cpus} --out alignment
    """
}

process PANGENOME_READ_SUMMARY {
    tag "${taxid}:${sample}"
    cpus 1
    memory '16 GB'
    time '8h'
    conda 'conda-forge::python=3.11 conda-forge::numpy=1.26.4'
    input:
    tuple val(taxid),val(sample),path(alignment),path(reference)
    path(helpers)
    output:
    tuple val(taxid),path('case'),emit:files
    script:
    """
    python3 pangenome_read_qc.py summarize --sample '${sample}' --mapper '${params.pangenome_read_qc_mapper}' \\
        --reads '${alignment}/reads.tsv' --gaf '${alignment}/alignments.gaf.gz' --annotation '${reference}' --out case
    cp '${alignment}'/* case/
    cp '${reference}/chromosome_scope.json' case/
    cp '${reference}/reference_versions.tsv' case/
    """
}

process PANGENOME_READ_REPORT {
    tag "${taxid}"
    cpus 1
    memory '4 GB'
    time '1h'
    conda 'conda-forge::r-base=4.3.3 conda-forge::r-ggplot2=3.5.2 conda-forge::r-readr=2.1.5 conda-forge::r-jsonlite=2.0.0'
    publishDir "${params.outdir}/pangenome/${taxid}/qc/reads",mode:params.publish_dir_mode,
        pattern:'report/*',saveAs:{it.replaceFirst('^report/','')}
    input:
    tuple val(taxid),path(plan),path(cases,stageAs:'cases/case??/*'),path(indexes,stageAs:'indexes/index??')
    path(plotter)
    output:
    tuple val(taxid),path('report/read_qc_report.md'),emit:report
    tuple val(taxid),path('report/*'),emit:files
    path('report/read_qc_versions.tsv'),emit:versions
    script:
    """
    mkdir report
    cp '${plan}'/* report/
    if [ -d cases ]; then cp -rL cases report/; fi
    if [ -d indexes ]; then
        mkdir report/index
        for directory in indexes/*; do
            cp "\$directory"/*.json "\$directory/sha256.tsv" "\$directory/vg_version.txt" report/index/
        done
    fi
    Rscript '${plotter}' report
    """
}

workflow PANGENOME_READ_QC {
    take:
    ch_graph  // taxid, biological CLIP GBZ, audited identity ledger
    ch_hifi   // meta, full-individual HiFi FASTQ; never Hi-C or phased assembly sequence
    reuse
    helpers
    plotter
    main:
    if(!(params.pangenome_read_qc_mapper in ['giraffe','graphaligner'])) error 'pangenome_read_qc_mapper must be giraffe or graphaligner'
    if((params.pangenome_read_qc_cpus as int)<3 || (params.pangenome_read_qc_max_forks as int)<1) error 'Read QC needs >=3 CPUs and >=1 concurrent task'
    inputs=ch_graph.combine(ch_hifi.map { meta,reads -> [sample:meta.sample.toString(),reads:reads.toAbsolutePath().toString()] }.toList().map { rows -> [sources:rows] })
        .map { taxid,gbz,ledger,payload ->
            def lines=ledger.readLines()
            def column=(lines[0].split('\t') as List).indexOf('sample')
            if(column<0) error 'Graph identity ledger lacks sample column'
            def members=lines.drop(1).findAll { it }.collect { it.split('\t',-1)[column] } as Set
            def selected=payload.sources.findAll { it.sample in members }.sort { a,b -> a.sample<=>b.sample }
            tuple(taxid,gbz,ledger,selected,selected.collect { file(it.reads,checkIfExists:true) }) }
    PANGENOME_READ_PLAN(inputs,reuse,helpers)
    active=PANGENOME_READ_PLAN.out.files.filter { taxid,plan -> new groovy.json.JsonSlurper().parseText(plan.resolve('read_qc_scope.json').text).cases.size()>0 }
    graph_inputs=ch_graph.join(active).map { taxid,gbz,ledger,plan ->
        tuple(taxid,gbz,plan,!!new groovy.json.JsonSlurper().parseText(plan.resolve('read_qc_scope.json').text).reuse_bundle) }
    PANGENOME_READ_INDEX(graph_inputs,helpers)
    PANGENOME_READ_REFERENCE(PANGENOME_READ_INDEX.out.files.join(ch_graph).join(active)
        .map { taxid,bundle,gbz,ledger,plan -> tuple(taxid,bundle,ledger,new groovy.json.JsonSlurper().parseText(plan.resolve('read_qc_scope.json').text).gbz_sha256) },helpers)
    samples=active.flatMap { taxid,plan ->
        def scope=new groovy.json.JsonSlurper().parseText(plan.resolve('read_qc_scope.json').text)
        scope.cases.collect { r -> tuple(taxid,r.sample,file(r.reads,checkIfExists:true),r.reuse.sampled ?: '') }
    }
    PANGENOME_READ_SAMPLE(samples,helpers)
    PANGENOME_READ_ALIGN(PANGENOME_READ_SAMPLE.out.files.combine(PANGENOME_READ_INDEX.out.files,by:0).combine(active,by:0)
        .map { taxid,sample,reads,bundle,plan ->
            def scope=new groovy.json.JsonSlurper().parseText(plan.resolve('read_qc_scope.json').text)
            tuple(taxid,sample,reads,bundle,plan,!!scope.cases.find { it.sample==sample }.reuse[params.pangenome_read_qc_mapper]) },helpers)
    PANGENOME_READ_SUMMARY(PANGENOME_READ_ALIGN.out.files.combine(PANGENOME_READ_REFERENCE.out.files,by:0),helpers)
    PANGENOME_READ_REPORT(PANGENOME_READ_PLAN.out.files.combine(PANGENOME_READ_SUMMARY.out.files.toList().map { rows -> [rows:rows] })
        .combine(PANGENOME_READ_INDEX.out.files.toList().map { rows -> [rows:rows] })
        .map { taxid,plan,payload,indexes -> tuple(taxid,plan,payload.rows.findAll { it[0]==taxid }.sort { a,b -> a[1].toString()<=>b[1].toString() }.collect { it[1] },indexes.rows.findAll { it[0]==taxid }.collect { it[1] }) },plotter)
    emit:
    report=PANGENOME_READ_REPORT.out.report
    files=PANGENOME_READ_REPORT.out.files
    versions=PANGENOME_READ_REPORT.out.versions
}
