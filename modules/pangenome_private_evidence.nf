process PANGENOME_PRIVATE_PLAN {
    tag "$taxid"
    cpus 1
    memory '2 GB'
    time '12h'
    scratch false
    conda 'conda-forge::python=3.11'
    input:
    tuple val(taxid), val(spec), path(ledger), path(reads,stageAs:'reads/*'), path(databases,stageAs:'db/*')
    path planner
    path library
    output:
    tuple val(taxid), path('private.json')
    script:
    def data = groovy.json.JsonOutput.toJson(spec)
    """
    cat > cohort.json <<'JSON'
    ${data}
    JSON
    python3 '${planner}' --ledger '${ledger}' --spec cohort.json
    """
}

process PANGENOME_PRIVATE_WINDOWS {
    cpus 1
    memory '32 GB'
    time '12h'
    conda 'conda-forge::python=3.11 conda-forge::numpy=1.26.4'
    input:
    tuple val(key),val(meta),path(manifest),path(gfa),path(ledger),path(sharing,stageAs:'sharing/*')
    path helpers
    output:
    tuple val(key),path('windows'),emit:windows
    script:
    """
    python3 - <<'PY'
    import json,hashlib
    m=json.load(open('${manifest}'))
    if hashlib.sha256(open('${ledger}', 'rb').read()).hexdigest()!=m['ledger_sha256']:
        raise ValueError('Graph identity ledger changed')
    from pangenome_private_candidates import prepare
    prepare('${gfa}','${ledger}','sharing','${meta.focal}','windows',m['window'],m['quota'],m['seed'])
    PY
    """
}

process PANGENOME_PRIVATE_ASSEMBLY {
    tag "${target.id}"
    cpus 4
    memory '24 GB'
    time '4h'
    maxForks 2
    conda 'bioconda::minimap2=2.31 conda-forge::python=3.11 conda-forge::numpy=1.26.4'
    input:
    tuple val(key),val(target),path(fasta),path(windows)
    path helpers
    output:
    tuple val(key),path('evidence'),emit:evidence
    script:
    def meta=groovy.json.JsonOutput.toJson(target)
    def batch=Math.max(4000000000L,(target.bases as long)+1L)
    """
    set -euo pipefail
    mkdir evidence
    cat > target.json <<'JSON'
    ${meta}
    JSON
    python3 - <<'PY'
    import hashlib,json
    h=hashlib.sha256()
    with open('${fasta}','rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    assert h.hexdigest()==json.load(open('target.json'))['sha256'],'Assembly identity changed'
    PY
    date -u +%FT%TZ > evidence/start.txt
    minimap2 --version > evidence/minimap2_version.txt
    minimap2 -x asm20 -I ${batch} -t ${task.cpus} -d target.mmi '${fasta}' 2> evidence/index.log
    minimap2 -x asm20 -c --eqx --secondary=yes -N 50 -t ${task.cpus} target.mmi windows/queries.fasta 2> evidence/mapping.log | gzip -c > evidence/alignments.paf.gz
    python3 pangenome_private_evidence.py assembly --paf evidence/alignments.paf.gz --queries windows/queries.fasta --regions windows/regions.tsv --target target.json --out evidence
    cp target.json evidence/
    date -u +%FT%TZ > evidence/end.txt
    """
}

process PANGENOME_PRIVATE_QUERY_MERS {
    cpus 2
    memory '4 GB'
    time '1h'
    conda 'bioconda::meryl=1.4.2'
    input:
    tuple val(key),val(k),path(windows)
    output:
    tuple val(key),path('query.meryl')
    script:
    """
    meryl count k=${k} threads=${task.cpus} memory=3 windows/queries.fasta output query.meryl
    """
}

process PANGENOME_PRIVATE_READ_MERS {
    tag "${source.individual}"
    cpus 4
    memory '16 GB'
    time '8h'
    maxForks 2
    conda 'bioconda::meryl=1.4.2 conda-forge::python=3.11 conda-forge::numpy=1.26.4'
    input:
    tuple val(key),val(source),path(database),path(queries),path(windows),val(k)
    path helpers
    output:
    tuple val(key),path('evidence'),emit:evidence
    script:
    """
    set -euo pipefail
    mkdir evidence
    python3 - <<'PY'
    import hashlib
    assert hashlib.sha256(open('${database}/merylIndex','rb').read()).hexdigest()=='${source.index_sha256}','Read DB index changed'
    PY
    meryl --version > evidence/meryl_version.txt 2>&1
    meryl statistics '${database}' threads=${task.cpus} > evidence/read_statistics.txt 2> evidence/statistics.log
    meryl intersect '${database}' '${queries}' output subset.meryl threads=${task.cpus} memory=12 2> evidence/intersect.log
    meryl print subset.meryl threads=${task.cpus} 2> evidence/print.log | gzip -c > evidence/query_read_counts.tsv.gz
    python3 pangenome_private_evidence.py kmers --counts evidence/query_read_counts.tsv.gz --queries windows/queries.fasta --regions windows/regions.tsv --statistics evidence/read_statistics.txt --individual '${source.individual}' --k ${k} --out evidence
    """
}

process PANGENOME_PRIVATE_REPORT {
    cpus 1
    memory '4 GB'
    time '1h'
    conda 'conda-forge::python=3.11 conda-forge::r-base=4.3.3 conda-forge::r-ggplot2=3.5.2 conda-forge::r-readr=2.1.5'
    input:
    tuple val(key),val(meta),path(manifest),path(windows),path(assemblies,stageAs:'assembly??/*'),path(reads,stageAs:'read??/*')
    path presenter
    path plotter
    output:
    tuple val(key),val(meta),path('report')
    script:
    """
    python3 '${presenter}' --manifest '${manifest}' --windows windows --out report
    if [[ -s windows/queries.fasta ]]; then Rscript '${plotter}' report; fi
    mkdir -p report/native report/windows
    cp -rL windows/. report/windows/
    for directory in assembly* read*; do
        if [ -d "\$directory" ]; then cp -rL "\$directory" report/native/; fi
    done
    """
}

process PANGENOME_PRIVATE_INDEX {
    tag "${taxid}"
    cpus 1
    memory '2 GB'
    time '1h'
    conda 'conda-forge::python=3.11 conda-forge::r-base=4.3.3 conda-forge::r-ggplot2=3.5.2 conda-forge::r-readr=2.1.5'
    publishDir "${params.outdir}/pangenome/${taxid}/private",mode:params.publish_dir_mode,
        pattern:'private/*',saveAs:{it.replaceFirst('^private/','')}
    input:
    tuple val(taxid),val(focals),path(reports,stageAs:'focal??/*')
    path helper
    path cohort_plotter
    output:
    tuple val(taxid),path('private/private_evidence_report.md'),emit:report
    tuple val(taxid),path('private/*'),emit:files
    path 'private/private_versions.tsv',emit:versions
    script:
    def names=groovy.json.JsonOutput.toJson(focals)
    """
    python3 '${helper}' private-index --focals '${names}' --out private
    if compgen -G 'private/*/assembly_evidence.tsv' > /dev/null; then Rscript '${cohort_plotter}' private; fi
    """
}

workflow PANGENOME_PRIVATE_EVIDENCE {
    take:
    graphs  // taxid, CLIP GFA, audited ledger, assembly identities, FASTAs
    sharing
    hifi
    meryl
    main:
    repo = "${moduleDir}/.."
    helpers = ['pangenome_private_candidates.py','pangenome_private_evidence.py','pangenome_sharing.py','pangenome_read_alignments.py'].collect { file("${repo}/py_scripts/${it}",checkIfExists:true) }
    // Only individual HiFi inputs can support this measurement. Never use paired shotgun databases.
    readSets = hifi.map { meta, fq -> tuple(meta.sample.toString(), fq) }
        .join(meryl.filter { meta, db -> meta.assembler == 'hifiasm' }
            .map { meta, db -> tuple(meta.sample.toString(), db) }, remainder:true)
        .toList().map { rows -> [all:rows] }
    inputs = graphs.combine(readSets).map { taxid,gfa,ledger,records,fastas,bundle ->
        def sources = bundle.all.findAll { it[0] in records*.sample }.sort { it[0] }
        def spec = sources.collect { sample,fq,db ->
            if (!fq || !db) error "Missing current HiFi or meryl output for ${sample}"
            [sample:sample,fastq:fq.name,database:db.name]
        }
        tuple(taxid, [taxid:taxid,assemblies:records,reads:spec,k:params.kmer_size ?: 21],
            ledger, sources.collect { it[1] }, sources.collect { it[2] })
    }
    library = file("${repo}/py_scripts/pangenome_optional.py",checkIfExists:true)
    PANGENOME_PRIVATE_PLAN(inputs,file("${repo}/py_scripts/prepare_private_evidence_inputs.py"),library)

    cohorts = PANGENOME_PRIVATE_PLAN.out.join(inputs).join(graphs).join(sharing)
        .map { taxid,plan,spec,audit,fqs,dbs,gfa,ledger,records,fastas,tables ->
            def m = new groovy.json.JsonSlurper().parseText(plan.text)
            def files = [tables].flatten().findAll { it.name in ['haplotype.hist.tsv','individual.hist.tsv'] }.sort { it.name }
            if (files.size()!=2) error "Missing Panacus histograms for ${taxid}"
            tuple(taxid,plan,m,gfa,ledger,files,fastas,dbs)
        }
    configured = cohorts.flatMap { taxid,plan,m,gfa,ledger,files,fastas,dbs ->
        m.reads.collect { row ->
            def meta = [taxid:taxid,focal:row.individual,k:m.k]
            tuple(taxid+'__'+row.individual,meta,plan,m,gfa,ledger,files,fastas,dbs)
        }
    }
    PANGENOME_PRIVATE_WINDOWS(configured.map { key,meta,p,m,gfa,ledger,files,fastas,dbs ->
        tuple(key,meta,p,gfa,ledger,files)
    },helpers)
    windows = PANGENOME_PRIVATE_WINDOWS.out.windows
    active = configured.join(windows).filter { row -> row[-1].resolve('queries.fasta').size() > 0 }
    targets = active.flatMap { key,meta,p,m,gfa,ledger,files,fastas,dbs,win ->
        m.targets.collect { t ->
            def fasta = fastas.find { it.name == t.fasta.tokenize('/').last() }
            if (!fasta) error "Missing audited target ${t.id}"
            tuple(key,t,fasta,win)
        }
    }
    PANGENOME_PRIVATE_ASSEMBLY(targets,helpers)
    withReads = active.filter { row -> row[3].reads.any { it.status=='available' } }
    PANGENOME_PRIVATE_QUERY_MERS(withReads.map { row -> tuple(row[0],row[1].k,row[-1]) })
    read_jobs = withReads.join(PANGENOME_PRIVATE_QUERY_MERS.out)
        .flatMap { key,meta,p,m,gfa,ledger,files,fastas,dbs,win,query ->
            m.reads.findAll { it.status=='available' }.collect { r ->
                def db = dbs.find { it.name == r.database }
                if (!db) error "Missing meryl database for ${r.individual}"
                tuple(key,r,db,query,win,r.k)
            }
        }
    PANGENOME_PRIVATE_READ_MERS(read_jobs,helpers)
    report_inputs = configured.map { row -> tuple(row[0],row[1],row[2]) }.join(windows)
        .combine(PANGENOME_PRIVATE_ASSEMBLY.out.evidence.toList().map { [rows:it] })
        .combine(PANGENOME_PRIVATE_READ_MERS.out.evidence.toList().map { [rows:it] })
        .map { key,meta,p,win,a,r ->
            def ordered = { rows -> rows.findAll { it[0]==key }.collect { it[1] }.sort { it.toString() } }
            tuple(key,meta,p,win,ordered(a.rows),ordered(r.rows))
        }
    PANGENOME_PRIVATE_REPORT(report_inputs,file("${repo}/py_scripts/pangenome_private_report.py"),file("${repo}/r_scripts/pangenome_private_evidence.R"))
    PANGENOME_PRIVATE_INDEX(PANGENOME_PRIVATE_REPORT.out.map { key,meta,p -> tuple(meta.taxid,meta.focal,p) }.groupTuple().map { taxid,focals,reports ->
        def indices=(0..<focals.size()).toList().sort { a,b -> focals[a]<=>focals[b] }
        tuple(taxid,indices.collect { focals[it] },indices.collect { reports[it] }) },file("${repo}/py_scripts/pangenome_optional.py"),file("${repo}/r_scripts/pangenome_private_cohort.R"))
    emit:
    report=PANGENOME_PRIVATE_INDEX.out.report
    versions=PANGENOME_PRIVATE_INDEX.out.versions
}
