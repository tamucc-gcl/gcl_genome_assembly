process PANGROWTH_BUILD {
    cpus 4
    memory '4 GB'
    time '1h'
    conda "${moduleDir}/../environments/pangrowth.yaml"
    input:
    val(source_url)
    path(local_archive, stageAs:'local-source.tar.gz')
    output:
    path('bundle'),emit:tool
    script:
    """
    set -euo pipefail
    archive=local-source.tar.gz
    if [[ -n '${source_url}' ]]; then
        archive=remote-source.tar.gz
        curl -fsSL --retry 3 -o "\$archive" -- '${source_url}'
    fi
    printf '%s  %s\\n' '64b43670016ddec8d3510cace053db407d0028e1299ac54d7fe3bc2cb3285ee7' "\$archive" | sha256sum -c -
    mkdir source bundle
    tar -xzf "\$archive" -C source --strip-components=1
    cmake -S source -B build -DPANGROWTH_WITH_GGCAT=OFF -DPANGROWTH_USE_SYSTEM_RMATH=OFF \\
      -DCMAKE_C_FLAGS="-I\$CONDA_PREFIX/include" -DCMAKE_CXX_FLAGS="-I\$CONDA_PREFIX/include" \\
      -DCMAKE_EXE_LINKER_FLAGS="-L\$CONDA_PREFIX/lib -Wl,-rpath,\$CONDA_PREFIX/lib" > bundle/build.log 2>&1
    cmake --build build -j ${task.cpus} >> bundle/build.log 2>&1
    cp build/pangrowth bundle/
    python3 - <<'PY'
    import glob,hashlib,json,os
    from pathlib import Path
    packages=[json.loads(Path(p).read_text()) for p in glob.glob(os.environ['CONDA_PREFIX']+'/conda-meta/*.json')]
    result=dict(commit='ed36fa75b873d280a937280ec2421ae724b36424',source_sha256='64b43670016ddec8d3510cace053db407d0028e1299ac54d7fe3bc2cb3285ee7',
      binary_sha256=hashlib.sha256(Path('bundle/pangrowth').read_bytes()).hexdigest(),ggcat=False,bundled_rmath=True,
      packages=[{k:r[k] for k in ['name','version','build']} for r in packages])
    Path('bundle/build.json').write_text(json.dumps(result,indent=2)+'\\n')
    PY
    """
}

process PANGROWTH_PREPARE {
    cpus 4
    memory '128 GB'
    time '4h'
    conda 'bioconda::odgi=0.9.4 conda-forge::python=3.11'
    input:
    tuple val(taxid),path(og),path(identities),path(expected)
    path(helper)
    output:
    tuple val(taxid),path('sequences'),emit:dataset
    tuple val(taxid),path('sequences/*.json'),emit:scope
    tuple val(taxid),path('sequences/*.tsv'),emit:ledger
    script:
    """
    set -euo pipefail
    expected_sha=\$(python3 -c 'import json;print(json.load(open("${expected}"))["source_og_sha256"])')
    actual=\$(sha256sum '${og}' | cut -d' ' -f1)
    [[ "\$expected_sha" =~ ^[a-f0-9]{64}\$ && "\$actual" == "\$expected_sha" ]] || { echo 'Accepted CLIP identity mismatch' >&2; exit 1; }
    odgi paths -i '${og}' -f | python3 '${helper}' prepare --identities '${identities}' --expected '${expected}' --out sequences
    """
}

process PANGROWTH_COUNT {
    tag "${unit}:k${k}"
    maxForks 4
    cpus 8
    memory { task.attempt==1 ? '96 GB' : '192 GB' }
    time '8h'
    conda "${moduleDir}/../environments/pangrowth.yaml"
    input:
    tuple val(taxid),val(unit),val(k),path(dataset)
    path(tool)
    path(helper)
    output:
    tuple val(taxid),path('native/*'),emit:files
    script:
    """
    python3 '${helper}' native --binary '${tool}/pangrowth' --directory '${dataset}' --unit '${unit}' --k ${k} --threads ${task.cpus} --out native
    """
}

process PANGROWTH_REPORT {
    cpus 1
    memory '4 GB'
    time '1h'
    conda 'conda-forge::python=3.11 conda-forge::r-base=4.3.3 conda-forge::r-ggplot2=3.5.2 conda-forge::r-readr=2.1.5'
    publishDir "${params.outdir}/pangenome/${taxid}/pangrowth",mode:params.publish_dir_mode,pattern:'accumulation/*',saveAs:{it.replaceFirst('^accumulation/','')}
    input:
    tuple val(taxid),path(metadata,stageAs:'inputs/*'),path(native_files,stageAs:'native/*'),path(baseline,stageAs:'panacus/*')
    path(tool)
    val(k_values)
    path(helper)
    path(plotter)
    output:
    tuple val(taxid),path('accumulation/report/pilot_report.md'),emit:report
    tuple val(taxid),path('accumulation/*'),emit:files
    path 'accumulation/report/pangrowth_versions.tsv',emit:versions
    script:
    """
    set -euo pipefail
    mkdir -p accumulation/inputs accumulation/native accumulation/panacus accumulation/build
    cp -L inputs/* accumulation/inputs/
    cp -L native/* accumulation/native/
    cp -L panacus/* accumulation/panacus/
    cp '${tool}/build.json' '${tool}/build.log' accumulation/build/
    python3 '${helper}' report --directory inputs --raw native --panacus panacus --ks '${k_values}' --out accumulation/report
    Rscript '${plotter}' accumulation/report
    python3 - <<'PY'
    import csv,json
    m=json.load(open('accumulation/build/build.json'))
    with open('accumulation/report/pangrowth_versions.tsv','w',newline='') as f:
        w=csv.writer(f,delimiter='\\t',lineterminator='\\n');w.writerow(['process','tool','version'])
        w.writerow(['PANGENOME_PANGROWTH','pangrowth',m['commit']])
    PY
    """
}

workflow PANGENOME_PANGROWTH {
    take:
    graphs // taxid, OG, ledger, expected.json from accepted Gretl preparation
    sharing
    main:
    ks=params.pangenome_pangrowth_ks.toString().split(',').collect { it as int }
    if(!ks || ks.size()!=ks.unique(false).size() || ks.any { it<1 || it>31 }) error 'Use distinct Pangrowth k values in 1..31'
    repo="${moduleDir}/.."
    helper=file("${repo}/py_scripts/pangrowth.py",checkIfExists:true)
    // Hash a remote source by URL and verify its pinned content inside the build.
    archive=params.pangenome_pangrowth_archive.toString()
    remote=archive.startsWith('https://') || archive.startsWith('http://')
    if (remote && archive.contains("'")) error 'Invalid Pangrowth source URL'
    PANGROWTH_BUILD(graphs.map { row -> remote ? archive : '' }.first(),
        remote ? [] : file(archive,checkIfExists:true))
    PANGROWTH_PREPARE(graphs,helper)
    PANGROWTH_COUNT(PANGROWTH_PREPARE.out.dataset.flatMap { taxid,dataset -> ['haplotype','individual'].collectMany { unit -> ks.collect { k -> tuple(taxid,unit,k,dataset) } } },PANGROWTH_BUILD.out.tool,helper)
    metadata=PANGROWTH_PREPARE.out.scope.join(PANGROWTH_PREPARE.out.ledger).map { taxid,a,b -> tuple(taxid,[a,b].flatten()) }
    counts=PANGROWTH_COUNT.out.files.groupTuple(size:2*ks.size()).map { taxid,files -> tuple(taxid,files.flatten().sort { it.toString() }) }
    PANGROWTH_REPORT(metadata.join(counts).join(sharing.map { taxid,files -> tuple(taxid,files.findAll { it.name in ['denominators.json','haplotype.growth.tsv','individual.growth.tsv','haplotype.groups.tsv','individual.groups.tsv'] }) }),
        PANGROWTH_BUILD.out.tool,ks.join(','),helper,file("${repo}/r_scripts/pangrowth.R",checkIfExists:true))
    emit:
    report=PANGROWTH_REPORT.out.report
    versions=PANGROWTH_REPORT.out.versions
}
