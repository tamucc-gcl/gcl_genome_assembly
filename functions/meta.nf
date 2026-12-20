/*
========================================================================================
    META SCHEMA + BUILDERS — single source of truth for the `meta` map
========================================================================================
    Repo location: functions/meta.nf

    `meta` is the per-sample (later per-haplotype) carrier threaded through every process
    as the first element of tuple(meta, ...). Built ONCE here so the shape lives in one place.

    SAMPLE-LEVEL meta (emitted by parseSampleSheet):
      id           unique id (== sample at sample level)
      sample       sample identifier
      haplotype    null until assembly; then 'hap1' | 'hap2' | 'primary'
      ploidy       ORGANISM ploidy as an integer (1, 2, 4, ...) -> genomescope -p, hifiasm --n-hap
      n_hap        OUTPUT haplotype count: 1 (collapsed / short-read / forced-primary) |
                   2 (phased diploid via hifiasm) -> drives the assembly fork and
                   groupKey(sample, n_hap). DISTINCT from ploidy. Derived by default
                   (SPAdes->1; hifiasm-> 1 without Hi-C or if haploid, otherwise 2) but OVERRIDABLE via an optional
                   'n_hap' column — e.g. ploidy=2 + n_hap=1 = a collapsed diploid assembly.
      hifi/ont/hic/tellseq/shortread  booleans: which read types are present
      long_reads   derived from HiFi or ONT.
      assembler    'hifiasm' | 'spades'
      dedup        'purge_dups' | 'redundans' | 'none'   (selectable, input-independent)
      mito_tool    'mitohifi' | 'mitofinder' | 'pmat' | 'none'
      species      organism species (per-sample; falls back to params.mitohifi_species) — 4b
      taxid        optional NCBI taxonomy id (alternative to species) — 4b
      (scaffolding round count + scaffolder ordering are intentionally NOT in meta — see CACHING)

    PER-HAPLOTYPE meta (forkHaplotypeMeta — wired during Phase 1 module threading):
      id           "${sample}_hap1" | "${sample}_hap2" | "${sample}_primary"
      haplotype    'hap1' | 'hap2' | 'primary'
      (all other fields inherited unchanged)

    STRATEGY FIELD PRECEDENCE (assembler, ploidy, dedup, mito_tool):
      explicit per-row column value  >  global params.<field>  >  derived-from-data default

    BEHAVIOR PRESERVATION (Phase 1):
      - dedup default for hifiasm honors the existing params.run_purge_dups switch
        (so a HiFi+Hi-C run with run_purge_dups=false still resolves to dedup='none').
      - ploidy defaults to 'diploid' (=2); mito_tool defaults to 'mitohifi' when HiFi is present.
      => the legacy 4-column sheet resolves to a meta that reproduces current behavior
         (diploid organism, hifiasm -> ploidy=2, n_hap=2).

    CACHING:
      meta becomes part of each task's hash, so only stable per-sample identity/strategy fields
      live here. Volatile knobs (scaffolding round count, scaffolder ordering) are deliberately
      EXCLUDED — tuning e.g. params.hic_scaffold_rounds must not re-hash (and re-run) upstream
      assembly/QC tasks. Read params.hic_scaffold_rounds at point of use, and derive scaffolder
      ordering from meta.hic / meta.tellseq in routing (Phase 5).
========================================================================================
*/

// ---- Build the canonical sample-level meta map (validates; throws on bad config) ----
def buildMeta(Map a) {
    def sample  = a.sample_id?.toString()?.trim()
    def hasHifi = a.hifi      as boolean
    def hasOnt  = a.ont       as boolean
    def hasHic  = a.hic       as boolean
    def hasTell = a.tellseq   as boolean
    def hasSr   = a.shortread as boolean

    if (!sample) throw new IllegalArgumentException("missing sample_id")
    if (hasHifi && hasOnt) throw new IllegalArgumentException("Choose one long-read platform per sample")
    if (!(hasHifi || hasOnt || hasSr))
        throw new IllegalArgumentException(
            "sample '${sample}': no contig-capable reads (need HiFi, ONT or short-read shotgun; " +
            "Hi-C and TellSeq are scaffolding-only)")

    // precedence helper: row value > global param > derived default
    def pick = { rowVal, String paramKey, Closure derived ->
        def rv = rowVal?.toString()?.trim()
        if (rv) return rv
        if (params.containsKey(paramKey) && params[paramKey] != null) return params[paramKey].toString()
        return derived()
    }

    def assembler = pick(a.assembler, 'assembler') { (hasHifi || hasOnt) ? 'hifiasm' : 'spades' }

    // ORGANISM ploidy as a positive integer. Accept numeric (1|2|3|4|...) or the words
    // 'haploid'(1) / 'diploid'(2), case-insensitive. Drives genomescope -p and hifiasm --n-hap.
    def ploidyRaw = pick(a.ploidy, 'ploidy') { 'diploid' }
    def ploidyStr = ploidyRaw?.toString()?.trim()?.toLowerCase()
    def ploidyNum = (ploidyStr == 'haploid') ? 1 :
                    (ploidyStr == 'diploid') ? 2 :
                    (ploidyStr?.isInteger()  ? ploidyStr.toInteger() : null)

    // Optional per-sample haploid genome size (column > global param). null -> estimate / auto.
    def hgsize = pick(a.haploid_genome_size, 'haploid_genome_size') { null }

    def dedup     = pick(a.dedup,     'dedup') {
        if (hasOnt) 'none'
        else if (assembler == 'hifiasm')
            (params.containsKey('run_purge_dups') && params.run_purge_dups) ? 'purge_dups' : 'none'
        else
            'redundans'
    }
    def mito = pick(a.mito_tool, 'mito_tool') { hasHifi ? 'mitohifi' : (hasOnt ? 'none' : 'mitofinder') }

    // Organism identity — carried for the organelle reference lookup + plant/animal kingdom
    // decision (wired in Phase 4b). Per-sample; `species` falls back to the global
    // params.mitohifi_species (so single-species runs need no column). `taxid` is optional
    // (an unambiguous alternative to the name for the NCBI-taxonomy kingdom lookup).
    def species = pick(a.species, 'species') { null }
    def taxid   = pick(a.taxid,   'taxid')            { null }

    // enum / range validation
    if (!(assembler in ['hifiasm','spades']))
        throw new IllegalArgumentException("sample '${sample}': invalid assembler '${assembler}' (allowed: hifiasm, spades)")
    if (ploidyNum == null || ploidyNum < 1)
        throw new IllegalArgumentException("sample '${sample}': invalid ploidy '${ploidyRaw}' (allowed: a positive integer, or 'haploid'/'diploid')")
    if (!(dedup in ['purge_dups','redundans','none']))
        throw new IllegalArgumentException("sample '${sample}': invalid dedup '${dedup}' (allowed: purge_dups, redundans, none)")
    if (!(mito in ['mitohifi','mitofinder','pmat','none']))
        throw new IllegalArgumentException("sample '${sample}': invalid mito_tool '${mito}' (allowed: mitohifi, mitofinder, pmat, none)")

    // consistency: assembler must have its contig-source reads
    if (hasOnt && assembler != 'hifiasm')
        throw new IllegalArgumentException("sample '${sample}': ONT requires hifiasm")
    if (assembler == 'hifiasm' && !(hasHifi || hasOnt))
        throw new IllegalArgumentException("sample '${sample}': assembler=hifiasm but no HiFi or ONT reads provided")
    if (assembler == 'spades' && !hasSr)
        throw new IllegalArgumentException("sample '${sample}': assembler=spades but no short-read shotgun provided")
    if (assembler == 'spades' && dedup == 'purge_dups')
        throw new IllegalArgumentException("sample '${sample}': purge_dups is not supported on the short-read route")
    if (assembler == 'hifiasm' && dedup == 'redundans')
        throw new IllegalArgumentException("sample '${sample}': redundans is not supported on the HiFi route")

    // OUTPUT haplotype count (assembly fork + groupKey), DISTINCT from organism ploidy.
    if (hasOnt && hgsize && hgsize != 'auto' && !(hgsize.toString() ==~ /[1-9][0-9]*[kKmMgG]?/))
        throw new IllegalArgumentException("sample '${sample}': invalid haploid_genome_size")
    if (hasOnt && dedup != 'none')
        throw new IllegalArgumentException("sample '${sample}': ONT currently supports dedup=none")
    if (hasOnt && !(mito in ['none','pmat']))
        throw new IllegalArgumentException("sample '${sample}': ONT supports mito_tool=none or pmat")
    if (mito == 'pmat' && !hasOnt)
        throw new IllegalArgumentException("sample '${sample}': PMAT requires plant ONT reads")

    // Optional per-row 'n_hap' override; else derived: SPAdes -> 1 (collapsed);
    // hifiasm -> 1 without Hi-C or for haploid organisms, otherwise 2. The override lets a diploid organism (ploidy=2)
    // yield a single collapsed hifiasm assembly (n_hap=1, --primary) WITHOUT mislabeling it
    // as haploid (ploidy stays 2 for genomescope / --n-hap).
    def n_hapRaw = pick(a.n_hap, 'n_hap') { ((assembler == 'spades') || (ploidyNum == 1) || !hasHic) ? '1' : '2' }
    def n_hap = (n_hapRaw?.toString()?.trim()?.isInteger()) ? n_hapRaw.toString().trim().toInteger() : null
    if (!(n_hap in [1, 2]))
        throw new IllegalArgumentException("sample '${sample}': invalid n_hap '${n_hapRaw}' (allowed: 1 = one collapsed assembly, 2 = phased diploid)")
    if (assembler == 'spades' && n_hap != 1)
        throw new IllegalArgumentException("sample '${sample}': assembler=spades cannot output n_hap=${n_hap} (SPAdes yields a single collapsed assembly — use n_hap=1 or leave blank)")
    if (assembler == 'hifiasm' && params.hifiasm_primary && n_hap != 1)
        throw new IllegalArgumentException("sample '${sample}': hifiasm_primary requires n_hap=1; primary/alternate is not a phased pair")

    def result = [
        id:          sample,
        sample:      sample,
        haplotype:   null,
        ploidy:      ploidyNum,        // organism ploidy (genomescope -p, hifiasm --n-hap)
        haploid_genome_size: hgsize,   // per-sample --hg-size override; side-channel, stripped in main
        n_hap:       n_hap,            // output haplotype count (assembly fork + groupKey)
        species:     species,         // organism species — organelle ref + kingdom lookup (4b)
        taxid:       taxid,            // optional NCBI taxid — alternative to species (4b)
        hifi:        hasHifi,
        hic:         hasHic,
        tellseq:     hasTell,
        shortread:   hasSr,
        long_reads:  hasHifi || hasOnt,
        assembler:   assembler,
        dedup:       dedup,
        mito_tool:   mito
    ]
    // Avoid changing task hashes for existing non-ONT inputs.
    if (hasOnt) result.ont = true
    if (mito == 'pmat') {
        def accession = pick(a.plastid_accession, 'plastid_accession') { null }
        def size = pick(a.pmat_genome_bp, 'pmat_genome_bp') { null }
        if (!(accession ==~ /[A-Za-z][A-Za-z0-9_]*[.][0-9]+/))
            throw new IllegalArgumentException("sample '${sample}': PMAT requires a versioned plastid_accession")
        if ((size || !hasSr) && !(size ==~ /[1-9][0-9]*/))
            throw new IllegalArgumentException("sample '${sample}': supply pmat_genome_bp as a positive integer or provide matched shotgun reads for GenomeScope")
        result.plastid_accession = accession
        result.pmat_genome_bp = size
    }
    return result
}

// ---- Fork sample-level meta into per-haplotype metas (wired during Phase 1 threading) ----
//      Use after the assembler emits per-haplotype FASTAs:
//        ch_asm.flatMap { meta, fastas -> [forkHaplotypeMeta(meta), fastas].transpose()... }
//      (exact wiring handled when threading HIFIASM / the assembler selector)
def forkHaplotypeMeta(Map meta) {
    if (meta.n_hap == 1)
        return [ meta + [ id: "${meta.sample}_primary", haplotype: 'primary' ] ]
    return [
        meta + [ id: "${meta.sample}_hap1", haplotype: 'hap1' ],
        meta + [ id: "${meta.sample}_hap2", haplotype: 'hap2' ]
    ]
}
