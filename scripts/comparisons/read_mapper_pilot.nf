nextflow.enable.dsl=2

params.mapping_cpus = 10

process MAPPER_SAMPLE {
    tag "${sample}"
    cpus 1
    memory '4 GB'
    time '12h'
    conda 'conda-forge::python=3.11'
    input:
    tuple val(sample),path(reads)
    val(count)
    val(seed)
    path(helper)
    output:
    tuple val(sample),path('sampled'),emit:reads
    script:
    """
    python3 '${helper}' sample --sample '${sample}' --reads '${reads}' --count ${count} --seed '${seed}' --out sampled
    """
}

process MAPPER_INDEX {
    tag 'shared CLIP indexes and graph export'
    cpus 16
    memory '256 GB'
    time '24h'
    // Retain the expensive reusable products in work; do not publish/copy them into the review archive.
    scratch false
    errorStrategy 'terminate'
    conda 'bioconda::vg=1.76.1 conda-forge::python=3.11'
    input:
    path(gbz,stageAs:'source.gbz')
    val(expected)
    path(helper)
    output:
    path('bundle'),emit:bundle
    script:
    """
    set -euo pipefail
    mkdir bundle tmp
    echo '${expected}  source.gbz' | sha256sum -c -
    cp -L --reflink=auto source.gbz bundle/source.gbz
    python3 '${helper}' measure --out bundle/index.json --stdout bundle/index.stdout --stderr bundle/index.stderr -- \\
        vg autoindex -G bundle/source.gbz -w lr-giraffe -p bundle/graph -t ${task.cpus} -M 220G -T tmp
    # Fail closed if indexing changed the supplied graph or substituted a different GBZ.
    echo '${expected}  bundle/source.gbz' | sha256sum -c -
    test -z "\$(find bundle -name '*.gbz' ! -name source.gbz -print -quit)"
    test -s bundle/graph.dist
    test -s bundle/graph.longread.withzip.min
    test -s bundle/graph.longread.zipcodes
    python3 '${helper}' measure --out bundle/export.json --stdout bundle/graph.gfa --stderr bundle/export.stderr -- \\
        vg convert -f --no-translation -t ${task.cpus} bundle/source.gbz
    test -s bundle/graph.gfa
    chmod a-w bundle/graph.dist
    (cd bundle; sha256sum source.gbz graph.gfa graph.dist graph.longread.withzip.min graph.longread.zipcodes > sha256.tsv)
    vg version > bundle/vg_version.txt
    """
}

process MAPPER_ALIGN {
    tag "${sample}:${mapper}"
    cpus { params.mapping_cpus as int }
    memory '192 GB'
    time '24h'
    maxForks 2
    errorStrategy 'terminate'
    scratch false
    conda 'bioconda::vg=1.76.1 bioconda::graphaligner=1.0.20 conda-forge::python=3.11'
    input:
    tuple val(sample),path(reads),val(mapper),path(bundle)
    path(helper)
    output:
    tuple val(sample),val(mapper),path('evidence'),emit:files
    script:
    def threads = (task.cpus as int) - 2
    if(threads < 1) error 'mapping_cpus must be at least 3 (GraphAligner also uses two IO threads)'
    def command = mapper == 'giraffe' ?
        "vg giraffe -Z '${bundle}/source.gbz' -d '${bundle}/graph.dist' -m '${bundle}/graph.longread.withzip.min' -z '${bundle}/graph.longread.zipcodes' -f '${reads}/reads.fastq' -b hifi -t ${threads} -o GAF" :
        "GraphAligner -g '${bundle}/graph.gfa' -f '${reads}/reads.fastq' -a alignments.gaf -x vg --precise-clipping 0.9 -t ${threads}"
    def stdout = mapper == 'giraffe' ? 'alignments.gaf' : 'mapping.stdout'
    """
    set -euo pipefail
    python3 '${helper}' measure --out mapping.json --stdout '${stdout}' --stderr mapping.stderr -- ${command}
    test -f alignments.gaf
    python3 '${helper}' summarize --sample '${sample}' --mapper '${mapper}' --reads '${reads}/reads.tsv' --gaf alignments.gaf --out evidence
    cp mapping.json mapping.stderr '${reads}/sampling.json' '${reads}/reads.tsv' evidence/
    cp '${bundle}/sha256.tsv' evidence/graph_sha256.tsv
    gzip -c alignments.gaf > evidence/alignments.gaf.gz
    vg version > evidence/vg_version.txt
    GraphAligner --version > evidence/graphaligner_version.txt
    """
}

process MAPPER_REPORT {
    cpus 1
    memory '4 GB'
    time '1h'
    conda 'conda-forge::r-base=4.3.3 conda-forge::r-ggplot2=3.5.2 conda-forge::r-readr=2.1.5 conda-forge::r-jsonlite=2.0.0'
    publishDir "${params.outdir}/mapper_pilot",mode:'copy',pattern:'report/*',saveAs:{it.replaceFirst('^report/','')}
    input:
    path(evidence,stageAs:'cases/case??/*')
    path(bundle)
    path(scope)
    path(plotter)
    output:
    path('report/*')
    script:
    """
    mkdir -p report/index
    cp '${scope}' report/scope.json
    cp '${bundle}'/*.json '${bundle}'/*.stderr '${bundle}'/*.stdout '${bundle}'/*version.txt '${bundle}/sha256.tsv' report/index/
    cp -rL cases report/
    Rscript '${plotter}' report
    """
}

workflow {
    if(!params.inputs) error 'Supply --inputs prepared pilot input directory'
    def repo = "${projectDir}/../.."
    def scopeFile=file("${params.inputs}/scope.json",checkIfExists:true)
    def scope=new groovy.json.JsonSlurper().parseText(scopeFile.text)
    def helper=file("${projectDir}/read_mapper_pilot.py",checkIfExists:true)
    def reads=Channel.fromPath("${params.inputs}/reads.tsv",checkIfExists:true).splitCsv(header:true,sep:'\t')
        .map { row -> tuple(row.sample,file(row.reads,checkIfExists:true)) }
    MAPPER_SAMPLE(reads,scope.reads_per_sample,scope.seed,helper)
    MAPPER_INDEX(file(scope.gbz,checkIfExists:true),scope.gbz_sha256,helper)
    def jobs=MAPPER_SAMPLE.out.reads.combine(Channel.of('giraffe','graphaligner')).combine(MAPPER_INDEX.out.bundle)
    MAPPER_ALIGN(jobs,helper)
    MAPPER_REPORT(MAPPER_ALIGN.out.files.map { sample,mapper,evidence -> evidence }.collect(),MAPPER_INDEX.out.bundle,
        scopeFile,file("${repo}/r_scripts/read_mapper_pilot.R",checkIfExists:true))
}
