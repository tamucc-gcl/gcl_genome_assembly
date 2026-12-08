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
    for path,key in [('${gfa}','gfa_file_sha256'),('${ledger}','ledger_sha256')]:
        h=hashlib.sha256()
        with open(path,'rb') as f:
            for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
        assert h.hexdigest()==m[key], 'Audited input changed: '+path
    import csv
    rows=list(csv.DictReader(open('${ledger}'),delimiter='\t'))
    expected={(r['id'],r['sample'],r['sha256']) for r in rows}
    observed={(r['id'],r['sample'],r['sha256']) for r in m['targets']}
    assert expected==observed and len(rows)==len(m['targets']), 'Private targets differ from current graph cohort'
    assert str(m['taxid'])=='${meta.taxid}' and m['focal']=='${meta.focal}', 'Private scope identity mismatch'
    assert {r['individual'] for r in m['reads']}=={r['sample'] for r in rows}, 'Read availability differs from current cohort'
    from pangenome_private_candidates import prepare
    prepare('${gfa}','${ledger}','sharing',m['focal'],'windows',m['window'],m['quota'],m['seed'])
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
    Rscript '${plotter}' report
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
    Rscript '${cohort_plotter}' private
    """
}

workflow PANGENOME_PRIVATE_EVIDENCE {
    take:
    graphs // taxid, current biological GFA, current identity ledger
    sharing // taxid, current accepted Panacus tables
    settings // configured manifest records
    main:
    repo="${moduleDir}/.."
    helpers=['pangenome_private_candidates.py','pangenome_private_evidence.py','pangenome_sharing.py','pangenome_read_alignments.py'].collect { file("${repo}/py_scripts/${it}",checkIfExists:true) }
    configured=Channel.fromList(settings).map { r ->
        def p=file(r.manifest,checkIfExists:true)
        def m=new groovy.json.JsonSlurper().parse(p)
        def meta=[taxid:m.taxid.toString(),focal:m.focal.toString(),k:m.k]
        tuple(meta.taxid,meta,p,m)
    }.combine(graphs.toList().map { [rows:it] }).map { taxid,meta,p,m,current ->
        if(!current.rows.any { it[0].toString()==taxid }) error "Private evidence species ${taxid} has no active current graph"
        tuple(taxid,meta,p,m)
    }
    plans=graphs.combine(configured,by:0).combine(sharing,by:0).map { taxid,gfa,ledger,meta,p,m,tables ->
        def files=tables instanceof Collection ? tables : [tables]
        tuple(taxid+'__'+meta.focal,meta,p,gfa,ledger,files.findAll { it.name in ['haplotype.hist.tsv','individual.hist.tsv'] })
    }
    PANGENOME_PRIVATE_WINDOWS(plans,helpers)
    targets=configured.flatMap { taxid,meta,p,m -> m.targets.collect { t -> tuple(taxid+'__'+meta.focal,t,file(t.fasta,checkIfExists:true)) } }
    PANGENOME_PRIVATE_ASSEMBLY(targets.combine(PANGENOME_PRIVATE_WINDOWS.out.windows,by:0),helpers)
    reads=configured.flatMap { taxid,meta,p,m -> m.reads.findAll { it.status=='available' }.collect { r -> tuple(taxid+'__'+meta.focal,r,file(r.database,checkIfExists:true)) } }
    active=configured.filter { taxid,meta,p,m -> m.reads.any { it.status=='available' } }.map { taxid,meta,p,m -> tuple(taxid+'__'+meta.focal,m.k) }
    PANGENOME_PRIVATE_QUERY_MERS(active.combine(PANGENOME_PRIVATE_WINDOWS.out.windows,by:0))
    read_jobs=reads.combine(PANGENOME_PRIVATE_QUERY_MERS.out,by:0).combine(PANGENOME_PRIVATE_WINDOWS.out.windows,by:0)
        .map { key,r,db,query,windows -> tuple(key,r,db,query,windows,r.k) }
    PANGENOME_PRIVATE_READ_MERS(read_jobs,helpers)
    report_inputs=configured.map { taxid,meta,p,m -> tuple(taxid+'__'+meta.focal,meta,p) }
        .combine(PANGENOME_PRIVATE_WINDOWS.out.windows,by:0)
        .combine(PANGENOME_PRIVATE_ASSEMBLY.out.evidence.toList().map { [rows:it] })
        .combine(PANGENOME_PRIVATE_READ_MERS.out.evidence.toList().map { [rows:it] })
        .map { key,meta,p,windows,a,r -> tuple(key,meta,p,windows,a.rows.findAll { it[0]==key }.collect { it[1] },r.rows.findAll { it[0]==key }.collect { it[1] }) }
    PANGENOME_PRIVATE_REPORT(report_inputs,file("${repo}/py_scripts/pangenome_private_report.py"),file("${repo}/r_scripts/pangenome_private_evidence.R"))
    PANGENOME_PRIVATE_INDEX(PANGENOME_PRIVATE_REPORT.out.map { key,meta,p -> tuple(meta.taxid,meta.focal,p) }.groupTuple().map { taxid,focals,reports ->
        def indices=(0..<focals.size()).toList().sort { a,b -> focals[a]<=>focals[b] }
        tuple(taxid,indices.collect { focals[it] },indices.collect { reports[it] }) },file("${repo}/py_scripts/pangenome_optional.py"),file("${repo}/r_scripts/pangenome_private_cohort.R"))
    emit:
    report=PANGENOME_PRIVATE_INDEX.out.report
    versions=PANGENOME_PRIVATE_INDEX.out.versions
}
