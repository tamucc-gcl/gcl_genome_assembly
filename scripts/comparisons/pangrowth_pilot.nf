nextflow.enable.dsl=2
params.pangrowth_ks='21,31'
params.pangrowth_archive='https://codeload.github.com/gi-bielefeld/pangrowth/tar.gz/ed36fa75b873d280a937280ec2421ae724b36424'

process PANGROWTH_BUILD {
    cpus 4
    memory '4 GB'
    time '1h'
    conda "${projectDir}/../../environments/pangrowth-pilot.yaml"
    input:
    path(archive)
    output:
    path('bundle'),emit:tool
    script:
    """
    set -euo pipefail
    printf '%s  %s\\n' '64b43670016ddec8d3510cace053db407d0028e1299ac54d7fe3bc2cb3285ee7' '${archive}' | sha256sum -c -
    mkdir source bundle
    tar -xzf '${archive}' -C source --strip-components=1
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
    path(og)
    path(identities)
    path(expected)
    path(helper)
    output:
    path('sequences'),emit:dataset
    path('sequences/*.json'),emit:scope
    path('sequences/*.tsv'),emit:ledger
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
    conda "${projectDir}/../../environments/pangrowth-pilot.yaml"
    input:
    tuple val(unit),val(k)
    path(dataset)
    path(tool)
    path(helper)
    output:
    path('native/*'),emit:files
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
    publishDir "${params.outdir}",mode:params.publish_dir_mode,pattern:'pilot/*',saveAs:{it.replaceFirst('^pilot/','')}
    input:
    path(metadata,stageAs:'inputs/*')
    path(native_files,stageAs:'native/*')
    path(baseline,stageAs:'panacus/*')
    path(tool)
    val(k_values)
    path(helper)
    path(plotter)
    output:
    path('pilot/*'),emit:files
    script:
    """
    set -euo pipefail
    mkdir -p pilot/inputs pilot/native pilot/panacus pilot/build
    cp -L inputs/* pilot/inputs/
    cp -L native/* pilot/native/
    cp -L panacus/* pilot/panacus/
    cp '${tool}/build.json' '${tool}/build.log' pilot/build/
    python3 '${helper}' report --directory inputs --raw native --panacus panacus --ks '${k_values}' --out pilot/report
    Rscript '${plotter}' pilot/report
    """
}

workflow {
    if(!params.source || !params.gretl_results || !params.taxid) error 'Supply --source, --gretl_results and --taxid'
    def root=file("${params.source}/pangenome/${params.taxid}",checkIfExists:true)
    def ks=params.pangrowth_ks.toString().split(',').collect { it as int }
    if(!ks || ks.size()!=ks.unique(false).size() || ks.any { it<1 || it>31 }) error 'Use distinct k values in 1..31'
    def helper=file("${projectDir}/../../py_scripts/pangrowth_pilot.py",checkIfExists:true)
    PANGROWTH_BUILD(file(params.pangrowth_archive))
    PANGROWTH_PREPARE(file("${root}/${params.taxid}.og",checkIfExists:true),file("${root}/pangenome_identity.tsv",checkIfExists:true),
        file("${params.gretl_results}/pangenome/${params.taxid}/qc/gretl/expected.json",checkIfExists:true),helper)
    def tool=PANGROWTH_BUILD.out.tool
    def dataset=PANGROWTH_PREPARE.out.dataset
    PANGROWTH_COUNT(Channel.fromList(['haplotype','individual'].collectMany { unit -> ks.collect { k -> tuple(unit,k) } }),
        dataset,tool,helper)
    def baseline=['denominators.json','haplotype.growth.tsv','individual.growth.tsv','haplotype.groups.tsv','individual.groups.tsv'].collect { file("${root}/sharing/${it}",checkIfExists:true) }
    PANGROWTH_REPORT(PANGROWTH_PREPARE.out.scope.mix(PANGROWTH_PREPARE.out.ledger).collect().map { it.flatten() },
        PANGROWTH_COUNT.out.files.collect().map { it.flatten() },baseline,tool,ks.join(','),helper,
        file("${projectDir}/../../r_scripts/pangrowth.R",checkIfExists:true))
}
