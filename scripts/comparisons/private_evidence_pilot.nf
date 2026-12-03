nextflow.enable.dsl=2
params.private_inputs=null
params.outdir='private-evidence-results'

process PRIVATE_WINDOWS {
    cpus 1
    memory '32 GB'
    time '12h'
    conda 'conda-forge::python=3.11 conda-forge::numpy=1.26.4'
    publishDir "${params.outdir}/windows",mode:'copy'
    input:
    val options
    path gfa
    path ledger
    path sharing
    path helpers
    output:
    path 'windows',emit:windows
    script:
    def settings=groovy.json.JsonOutput.toJson(options)
    """
    cat > options.json <<'JSON'
    ${settings}
    JSON
    python3 - <<'PY'
    import json,hashlib
    m=json.load(open('options.json'))
    for path,key in [('${gfa}','gfa_file_sha256'),('${ledger}','ledger_sha256')]:
        h=hashlib.sha256()
        with open(path,'rb') as f:
            for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
        assert h.hexdigest()==m[key], 'Audited input changed: '+path
    from pangenome_private_candidates import prepare
    prepare('${gfa}','${ledger}','${sharing}',m['focal'],'windows',m['window'],m['quota'],m['seed'])
    PY
    """
}

process PRIVATE_ASSEMBLY {
    tag "${target.id}"
    cpus 4
    memory '24 GB'
    time '4h'
    maxForks 2
    conda 'bioconda::minimap2=2.31 conda-forge::python=3.11 conda-forge::numpy=1.26.4'
    publishDir "${params.outdir}/assemblies/${target.id}",mode:'copy'
    input:
    tuple val(target),path(fasta)
    path windows
    path helpers
    output:
    path 'evidence',emit:evidence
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

process PRIVATE_QUERY_MERS {
    cpus 2
    memory '4 GB'
    time '1h'
    conda 'bioconda::meryl=1.4.2'
    input:
    path windows
    val k
    output:
    path 'query.meryl'
    script:
    """
    meryl count k=${k} threads=${task.cpus} memory=3 windows/queries.fasta output query.meryl
    """
}

process PRIVATE_READ_MERS {
    tag "${source.individual}"
    cpus 4
    memory '16 GB'
    time '8h'
    maxForks 2
    conda 'bioconda::meryl=1.4.2 conda-forge::python=3.11 conda-forge::numpy=1.26.4'
    publishDir "${params.outdir}/reads/${source.individual}",mode:'copy'
    input:
    tuple val(source),path(database)
    path queries
    path windows
    val k
    path helpers
    output:
    path 'evidence',emit:evidence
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

process PRIVATE_REPORT {
    cpus 1
    memory '4 GB'
    time '1h'
    conda 'conda-forge::python=3.11 conda-forge::r-base=4.3.3 conda-forge::r-ggplot2=3.5.2 conda-forge::r-readr=2.1.5'
    publishDir "${params.outdir}/report",mode:'copy'
    input:
    path manifest
    path windows
    path assemblies,stageAs:'assembly??/*'
    path reads,stageAs:'read??/*'
    path presenter
    path plotter
    output:
    path 'report'
    script:
    """
    python3 '${presenter}' --manifest '${manifest}' --windows windows --out report
    Rscript '${plotter}' report
    """
}

workflow {
    if(!params.private_inputs) error 'Supply --private_inputs validated private_inputs.json'
    def m=new groovy.json.JsonSlurper().parse(file(params.private_inputs))
    def repo="${projectDir}/../.."
    def helpers=['pangenome_private_candidates.py','pangenome_private_evidence.py','pangenome_sharing.py','pangenome_read_alignments.py'].collect { file("${repo}/py_scripts/${it}",checkIfExists:true) }
    def manifest=file(params.private_inputs,checkIfExists:true)
    def windowOptions=['gfa_file_sha256','ledger_sha256','focal','window','quota','seed'].collectEntries { key -> [(key):m[key]] }
    PRIVATE_WINDOWS(windowOptions,file(m.gfa,checkIfExists:true),file(m.ledger,checkIfExists:true),file(m.sharing,checkIfExists:true),
        ['pangenome_private_candidates.py','pangenome_sharing.py'].collect { file("${repo}/py_scripts/${it}",checkIfExists:true) })
    PRIVATE_ASSEMBLY(Channel.fromList(m.targets).map { t -> tuple(t,file(t.fasta,checkIfExists:true)) },PRIVATE_WINDOWS.out.windows,helpers)
    def available=m.reads.findAll { it.status=='available' }
    if(available) {
        PRIVATE_QUERY_MERS(PRIVATE_WINDOWS.out.windows,m.k)
        PRIVATE_READ_MERS(Channel.fromList(available).map { r -> tuple(r,file(r.database,checkIfExists:true)) },PRIVATE_QUERY_MERS.out,PRIVATE_WINDOWS.out.windows,m.k,helpers)
        PRIVATE_REPORT(manifest,PRIVATE_WINDOWS.out.windows,PRIVATE_ASSEMBLY.out.evidence.collect(),PRIVATE_READ_MERS.out.evidence.collect(),
            file("${repo}/py_scripts/pangenome_private_report.py"),file("${repo}/r_scripts/pangenome_private_evidence.R"))
    } else {
        PRIVATE_REPORT(manifest,PRIVATE_WINDOWS.out.windows,PRIVATE_ASSEMBLY.out.evidence.collect(),[],
            file("${repo}/py_scripts/pangenome_private_report.py"),file("${repo}/r_scripts/pangenome_private_evidence.R"))
    }
}
