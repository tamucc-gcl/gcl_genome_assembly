include { PARTITION_ONT; SELECT_CORRECTED; FETCH_PMAT; ASSEMBLE_PMAT
          PLANT_RECONSTRUCT; PLANT_CHECK_READS; PLANT_COMPARE_ILLUMINA
          PLANT_FETCH_PGA; PLANT_PGA; PLANT_FETCH_PMGA; PLANT_PMGA
          PLANT_ANNOTATION_MAP; PLANT_SUMMARY } from '../modules/plant_organelles.nf'

workflow PLANT_ORGANELLES {
    take:
    reads
    identity
    estimates
    graphs
    corrected_ont

    main:
    def helper = { name -> file("$projectDir/py_scripts/$name",checkIfExists:true) }
    def paths = helper('plant_paths.py')
    def annotations = helper('plant_annotation.py')
    samples = reads.map { m,fq,r1,r2 -> tuple(m.sample,m,fq) }
        .join(identity)
        .map { id,m,fq,tax ->
            if (tax.kingdom!='plant') error "$id: PMAT requires a plant taxon"
            if (!(tax.name ==~ /[a-zA-Z][a-zA-Z .-]+/)) error "$id: supply a scientific plant name"
            tuple(id,m,fq,tax.name)
        }
    // The PMAT subsampling estimate is independent of nuclear hifiasm settings.
    sizes = samples.filter { id,m,fq,name -> m.pmat_genome_bp }
        .map { id,m,fq,name -> tuple(id,m.pmat_genome_bp) }
        .mix(samples.filter { id,m,fq,name -> !m.pmat_genome_bp }
            .map { id,m,fq,name -> tuple(id,id) }
            .join(estimates.map { m,p -> tuple(m.sample,p) })
            .map { id,key,p ->
                def bp=p.text.trim().replace(',','')
                if (!(bp ==~ /[1-9][0-9]*/)) error "$id: GenomeScope size unavailable. Supply pmat_genome_bp."
                tuple(id,bp)
            })
    PARTITION_ONT(samples.map { id,m,fq,name -> tuple(id,fq) },helper('partition_ont.py'))
    SELECT_CORRECTED(corrected_ont.join(PARTITION_ONT.out.selection,failOnMismatch:true,failOnDuplicate:true),
        helper('export_ont.py'))
    FETCH_PMAT()
    ASSEMBLE_PMAT(SELECT_CORRECTED.out.fasta.join(sizes,failOnMismatch:true),FETCH_PMAT.out)
    PLANT_RECONSTRUCT(ASSEMBLE_PMAT.out.map { id,dir -> tuple(id,dir.resolve('gfa_result')) },paths)
    PLANT_CHECK_READS(PLANT_RECONSTRUCT.out.join(PARTITION_ONT.out.validation,failOnMismatch:true),paths)
    decisions = PLANT_CHECK_READS.out
    // Every sample emits exactly one bait list, including when neither path is resolved.
    baits_ch = decisions.map { id,d ->
        tuple(id,['pt','mt'].collect { d.resolve(it+'.fa') }.findAll { it.isFile() })
    }
    context = samples.map { id,m,fq,name -> tuple(id,name,m.plastid_accession,
        params.pmat_compare_illumina && m.shortread) }
    inputs = decisions.join(context,failOnMismatch:true)
    PLANT_FETCH_PGA(context.map { id,name,ref,compare -> ref }.unique())
    PLANT_PGA(inputs.map { id,d,name,ref,compare -> tuple(ref,id,d) }
        .combine(PLANT_FETCH_PGA.out,by:0).map { ref,id,d,assets -> tuple(id,d,assets) })
    PLANT_FETCH_PMGA()
    PLANT_PMGA(decisions,PLANT_FETCH_PMGA.out)
    native_calls = PLANT_PGA.out.map { id,d -> tuple(id,'pt',d) }
        .mix(PLANT_PMGA.out.raw.map { id,d -> tuple(id,'mt',d) })
        .combine(inputs,by:0)
        .map { id,kind,dir,validation,name,ref,compare -> tuple(id,kind,dir,validation,name) }
    PLANT_ANNOTATION_MAP(native_calls,annotations,helper('plot_mito_circular.py'))
    // Optional shotgun comparisons reuse the ordinary GetOrganelle selected graphs.
    graph_sets = graphs.map { m,org,g -> tuple(m.sample,g) }.groupTuple()
    PLANT_COMPARE_ILLUMINA(inputs.filter { id,d,name,ref,compare -> compare }
        .map { id,d,name,ref,compare -> tuple(id,d) }
        .join(graph_sets,remainder:true)
        .filter { id,d,files -> d!=null }
        .map { id,d,files -> tuple(id,d,files ?: []) }, paths)
    comparisons = PLANT_COMPARE_ILLUMINA.out.mix(inputs.filter { id,d,name,ref,compare -> !compare }
        .map { id,d,name,ref,compare -> tuple(id,[]) })
    products = PLANT_ANNOTATION_MAP.out.groupTuple(size:2)
    PLANT_SUMMARY(products.join(inputs,failOnMismatch:true).join(comparisons,failOnMismatch:true)
        .map { id,dirs,d,name,ref,compare,folder -> tuple(id,dirs.sort{ it.name },d,folder,name,ref,compare) },annotations)

    emit:
    baits = baits_ch
    report = PLANT_SUMMARY.out.report
    versions = PLANT_SUMMARY.out.versions
}
