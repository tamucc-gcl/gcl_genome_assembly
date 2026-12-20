// Standalone circular plant organelle annotation and validation comparison.
nextflow.enable.dsl=2
params.pmat_result=null
params.org_source=null
params.org_validation=null
params.org_sample=null
params.plastid_accession=null
params.org_species=null
params.pmga_root=null
params.pga_assets=null

process PLANT_RECONSTRUCT {
    cpus 1
    memory '2 GB'
    time '20m'
    conda 'conda-forge::python=3.11'
    errorStrategy 'terminate'
    publishDir "${params.outdir}/evidence",mode:'copy'
    input:
    path graphs, stageAs:'gfa_result'
    path helper
    output:
    path 'paths'
    script:
    """
    python3 $helper prepare
    """
}

process PLANT_CHECK_READS {
    cpus 8
    memory '12 GB'
    time '4h'
    conda 'conda-forge::python=3.11 bioconda::minimap2=2.31'
    publishDir "${params.outdir}/evidence",mode:'copy'
    input:
    path paths
    path reads, stageAs:'validation.fq.gz'
    path sampling
    path helper
    output:
    path 'validation'
    script:
    """
    python3 $helper validate --threads ${task.cpus}
    """
}

process PLANT_COMPARE_ILLUMINA {
    cpus 4
    memory '4 GB'
    time '1h'
    conda 'conda-forge::python=3.11 bioconda::minimap2=2.31'
    publishDir "${params.outdir}/evidence",mode:'copy'
    input:
    path paths
    path plastid
    path mitochondrial
    path helper
    output:
    path 'comparison'
    script:
    """
    python3 $helper compare --threads ${task.cpus}
    """
}

process PLANT_FETCH_PGA {
    cpus 1
    memory '1 GB'
    time '20m'
    input:
    val accession
    output:
    path 'pga_assets'
    script:
    """
    set -euo pipefail
    mkdir -p pga_assets/reference
    cd pga_assets
    curl -fsSL --retry 4 -o PGA_v2.pl 'https://raw.githubusercontent.com/quxiaojian/PGA2/858d9b71233547c9f289c441c38988599524563d/PGA_v2.pl'
    echo '7e164c451bfbda2429e581c32e27ee8d832c43e041081bddc165beba2ea7d22f  PGA_v2.pl' | sha256sum -c -
    curl -fsSL --retry 4 -o reference/reference.gb 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${accession}&rettype=gbwithparts&retmode=text'
    awk -v acc='${accession}' '\$1=="VERSION" && \$2==acc {ok=1} END {exit !ok}' reference/reference.gb
    grep -q '^     CDS ' reference/reference.gb
    sha256sum reference/reference.gb PGA_v2.pl > sources.sha256
    """
}

process PLANT_PGA {
    cpus 2
    memory '8 GB'
    time '2h'
    conda 'conda-forge::perl=5.32.1 bioconda::blast=2.16.0'
    publishDir "${params.outdir}/native",mode:'copy'
    input:
    path paths
    path assets
    output:
    path 'pga'
    script:
    """
    set -euo pipefail
    mkdir target pga
    cp paths/header_pt.fa target/plastome.fasta
    # PGA2 strips the reference basename from its path, including matching directory names.
    mkdir refs
    cp $assets/reference/reference.gb refs/seed.gb
    cp $assets/sources.sha256 pga/
    # PGA2 can put a dollar sign in filenames passed unquoted to the shell.
    # One target per isolated task allows a fixed stem in a private script copy.
    awk '
        \$1=="my" && \$2=="\$random" && \$3=="=" { print "my \$random = q(pga_tmp);"; n++; next }
        { print }
        END { if (n!=1) { print "Unexpected PGA2 temporary filename declaration" > "/dev/stderr"; exit 1 } }
    ' $assets/PGA_v2.pl > PGA_task.pl
    sha256sum PGA_task.pl >> pga/sources.sha256
    perl PGA_task.pl -r refs -t target -o gb -f circular -w warning > pga/run.log 2>&1 || { tail -40 pga/run.log >&2; exit 1; }
    # PGA2 can exit successfully even when one of the underlying searches fails.
    if grep -Ei 'command line argument error|BLAST (database )?error|file is not accessible|closed filehandle|command not found|cannot exec|can.t exec' pga/run.log >&2; then
        exit 1
    fi
    test -s gb/plastome.gb || { tail -40 pga/run.log >&2; exit 1; }
    grep -q '^     CDS ' gb/plastome.gb || { tail -40 pga/run.log >&2; exit 1; }
    cp gb/* pga/
    blastn -version > pga/blast.version
    """
}

process PLANT_FETCH_PMGA {
    cpus 1
    memory '4 GB'
    time '6h'
    scratch false
    output:
    path 'PMGA_tools'
    script:
    """
    set -euo pipefail
    curl -fsSL --retry 4 -o PMGA.tar.gz https://ndownloader.figshare.com/files/49723380
    echo 'f2af896bbd51d43d648c48024acae2ee  PMGA.tar.gz' | md5sum -c -
    tar -xzf PMGA.tar.gz --no-same-owner
    mkdir -p PMGA_tools/{mnt,dev,proc,tmp}
    test -x PMGA_tools/usr/local/bin/mgavas_m
    rm PMGA.tar.gz
    """
}

process PLANT_PMGA {
    cpus 12
    memory '48 GB'
    time '12h'
    errorStrategy 'terminate'
    scratch false
    stageInMode 'symlink'
    publishDir "${params.outdir}/native",mode:'copy',pattern:'pmga_native'
    input:
    path paths
    path image
    output:
    path 'pmga_native', emit:raw
    script:
    """
    set -euo pipefail
    engine=\$(command -v singularity || command -v apptainer) || { echo 'Missing Singularity or Apptainer' >&2; exit 1; }
    mkdir -p pmga/output
    cp paths/header_mt.fa pmga/mito.fasta
    "\$engine" --version > pmga/engine.version
    "\$engine" exec --cleanenv --contain --bind "\$PWD/pmga:/mnt" --pwd /mnt "\$(realpath $image)" \\
      /usr/local/bin/mgavas_m -pid plantmt --in /mnt/mito.fasta --db 1 --outdir /mnt/output > pmga/run.log 2>&1 || { tail -50 pmga/run.log >&2; exit 1; }
    find pmga/output -type f -printf '%P\\t%s\\n' > pmga/inventory.tsv
    test -s pmga/output/plantmt.gbf || { tail -50 pmga/run.log >&2; exit 1; }
    mkdir pmga_native
    cp pmga/output/plantmt.gbf pmga/output/plantmt.gff pmga/{engine.version,inventory.tsv,run.log} pmga_native/
    tail -10 pmga/run.log
    """
}

process PLANT_ANNOTATION_MAP {
    tag "$kind"
    cpus 1
    memory '6 GB'
    time '1h'
    conda 'conda-forge::python=3.11 conda-forge::biopython conda-forge::pycirclize=1.10.1'
    publishDir "${params.outdir}/organelle",mode:'copy'
    input:
    tuple val(kind),path(annotated)
    path paths
    val sample
    val species
    path helper
    path plot
    output:
    path "{mitogenome,plastome}", arity:'1'
    script:
    def title=kind=='pt' ? 'plastome' : 'mitogenome'
    """
    set -euo pipefail
    export MPLBACKEND=Agg MPLCONFIGDIR="\$PWD/.mpl"
    python3 $helper normalize --sample '$sample' --tag '$kind' --species '$species'
    test -s $title/${sample}_${title}.gb
    python3 $plot --genbank $title/${sample}_${title}.gb --sample_id $sample --organelle $title \\
      --output $title/${sample}_${title}_circular.png --dpi 300 --width 12
    """
}

process PLANT_SUMMARY {
    cpus 1
    memory '2 GB'
    time '20m'
    conda 'conda-forge::python=3.11 conda-forge::biopython'
    publishDir "${params.outdir}/organelle",mode:'copy'
    input:
    path products
    path validation
    path comparison
    path pga
    val sample
    val species
    val ref
    path helper
    output:
    path 'report.md'
    script:
    """
    python3 $helper report --sample $sample --species '$species' --reference $ref
    """
}

workflow {
    if (!(params.org_sample ==~ /[a-zA-Z0-9][a-zA-Z0-9_.-]*/) ||
        !(params.org_species ==~ /[a-zA-Z][a-zA-Z .-]+/) ||
        !(params.plastid_accession ==~ /[A-Za-z0-9_]+[.][0-9]+/)) error 'Supply sample, species and a versioned plastid accession'
    def here = { name -> file("$projectDir/$name",checkIfExists:true) }
    def helper = here('plant_paths.py')
    def annotation = here('plant_annotation.py')
    def graph = file("${params.pmat_result}/gfa_result",checkIfExists:true)
    def orig = { name -> file("${params.org_source}/$name",checkIfExists:true) }
    def pgadb = params.pga_assets ? file(params.pga_assets,checkIfExists:true) : PLANT_FETCH_PGA(params.plastid_accession)
    def pmgadb = params.pmga_root ? file(params.pmga_root,checkIfExists:true) : PLANT_FETCH_PMGA()
    PLANT_RECONSTRUCT(graph,helper)
    def paths_ch=PLANT_RECONSTRUCT.out
    PLANT_CHECK_READS(paths_ch,file(params.org_validation,checkIfExists:true),orig('sampling.json'),helper)
    PLANT_COMPARE_ILLUMINA(paths_ch,orig('go_embplant_pt'),orig('go_embplant_mt'),helper)
    PLANT_PGA(paths_ch,pgadb)
    PLANT_PMGA(paths_ch,pmgadb)
    def inputs_ch=PLANT_PGA.out.map{ tuple('pt',it) }.mix(PLANT_PMGA.out.raw.map{ tuple('mt',it) })
    PLANT_ANNOTATION_MAP(inputs_ch,paths_ch,params.org_sample,params.org_species,annotation,
                         here('../../py_scripts/plot_mito_circular.py'))
    def products=PLANT_ANNOTATION_MAP.out.toSortedList { a,b -> a.name <=> b.name }
    PLANT_SUMMARY(products,PLANT_CHECK_READS.out,PLANT_COMPARE_ILLUMINA.out,PLANT_PGA.out,params.org_sample,
                  params.org_species,params.plastid_accession,annotation)
}
