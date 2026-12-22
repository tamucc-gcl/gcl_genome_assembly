nextflow.enable.dsl=2

include { parseSampleSheet } from '../../functions/input_validation.nf'
include { forkHaplotypeMeta } from '../../functions/meta.nf'
include { READ_PREPARATION } from '../../workflows/read_preparation.nf'
include { CONTIG_ASSEMBLY } from '../../workflows/contig_assembly.nf'
include { MAPPING_QC } from '../../modules/mapping_qc.nf'
include { PURGE_DUPS } from '../../modules/purge_dups.nf'

process MAKE_LONG_READ_FIXTURE {
    conda 'conda-forge::python=3.11 bioconda::samtools'
    cpus 1
    memory '2 GB'
    time '15m'
    input:
    path generator
    output:
    path 'reads'
    script:
    """
    python3 $generator
    """
}

workflow {
    MAKE_LONG_READ_FIXTURE(file("${projectDir}/long_read_fixture.py",checkIfExists:true))
    parsed = MAKE_LONG_READ_FIXTURE.out.map { dir ->
        def defaults = parseSampleSheet(dir.resolve('defaults.csv'))
        def inp = parseSampleSheet(dir.resolve('samples.csv'))
        def counts = (defaults.samples + inp.samples).collectEntries { m,r -> [(m.sample):m.n_hap] }
        if(counts != [HiFiDefault:1,HiFiPair:2,OntPair:2,HiFiHiC:2,OntHiC:2,OntDefault:1])
            error "Incorrect long-read defaults: $counts"
        if(!inp.capabilities.hifi || !inp.capabilities.ont || inp.capabilities.hic)
            error 'Wrong input capabilities'
        def selected = inp.samples.findAll { m,r -> m.dedup=='purge_dups' }*.first()*.sample
        if (!inp.capabilities.purge || selected.sort()!=['HiFiDefault','OntPair'] ||
            defaults.samples.any { m,r -> m.dedup!='none' })
            error "Incorrect external purge selection: $selected"
        log.info "Long-read assembly counts: $counts"
        inp.samples
    }
    samples = parsed.flatMap { items -> items }
    opts = [hifi:true,ont:true,hic:false,spades:false,shortread:false]
    READ_PREPARATION(samples, samples.map { m,r -> tuple(m.sample,m.ploidy) }, opts)
    READ_PREPARATION.out.kmer_reads.map { m,reads ->
        if(!m.hifi || reads.name != "${m.sample}.fastq.gz") error "Wrong k-mer input for ${m.sample}"
        m.sample
    }.toList().view { ids ->
        if(ids.sort()!=['HiFiDefault','HiFiPair']) error "Incorrect k-mer samples: $ids"
        "HiFi k-mer inputs: $ids"
    }
    traits = samples.map { m,r -> tuple(m.sample,[telomere_motif:'TTAGGG',ploidy:m.ploidy,haploid_genome_size:'auto']) }
    CONTIG_ASSEMBLY(READ_PREPARATION.out.reads, traits,
        READ_PREPARATION.out.genome_size.map { m,f -> tuple(m.sample,f) }, opts)
    assemblies = CONTIG_ASSEMBLY.out.assemblies.flatMap { m,files ->
        def units = forkHaplotypeMeta(m)
        def paths = files instanceof List ? files.sort { it.name } : [files]
        if(paths.size()!=units.size()) error "Wrong number of FASTAs for ${m.sample}"
        [units,paths].transpose().collect { unit,fa ->
            if(fa.name!="${m.sample}.${unit.haplotype}.p_ctg.fasta" || fa.size()==0)
                error "Wrong FASTA for ${unit.id}"
            tuple(m.sample,unit,fa)
        }
    }
    // Keep the baseline mapping check independent of the optional treatment.
    purge_input = assemblies.filter { s,m,fa -> m.dedup=='purge_dups' }
        .combine(READ_PREPARATION.out.long_reads.map { m,f -> tuple(m.sample,f) }, by:0)
        .map { s,m,fa,f -> tuple(m,fa,f) }
    PURGE_DUPS(purge_input)
    PURGE_DUPS.out.summary.map { m,t ->
        def fields=t.readLines()[1].split('\t')
        if(fields[0]!=m.id || fields[1]!=(m.ont ? 'map-ont':'map-hifi') || fields[5].toLong()<=0)
            error "Incorrect purge output for ${m.id}"
        m.id
    }.toList().view { ids ->
        if(ids.sort()!=['HiFiDefault_primary','OntPair_hap1','OntPair_hap2'])
            error "Wrong external purge tasks: $ids"
        "External purge tasks: $ids"
    }
    mapping = assemblies.combine(READ_PREPARATION.out.qc_reads.map { m,f -> tuple(m.sample,f) },by:0)
        .map { s,m,fa,f -> tuple(m,fa,f) }
    MAPPING_QC(mapping,false)
    MAPPING_QC.out.results.map { m,d ->
        def depth = d.resolve('avg_depth.txt').text.trim()
        if(!depth.isNumber() || depth.toDouble()<=0) error "No mapped depth for ${m.id}"
        "${m.id}\t$depth\n"
    }.collectFile(name:'depth.tsv',storeDir:params.outdir,sort:true)
}
