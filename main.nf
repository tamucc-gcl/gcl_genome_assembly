#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
========================================================================================
    Genome Assembly and Scaffolding Pipeline
========================================================================================
    Author: Jason Selwyn
    Description: Pipeline for assembling and scaffolding genomes from HiFi, ONT or paired shotgun reads with optional Hi-C
    
    MODULAR DESIGN:
    - Maximum parallelization
    - Reusable QC workflows as "functions"
    - Clear separation of concerns
    - Optional misassembly correction (Inspector)
    - Optional decontamination at multiple stages
    - Conditional iterative scaffolding (second round only when beneficial)
    - Gap filling using TGSGapCloser
========================================================================================
*/

/*
========================================================================================
    PARAMETERS - FLATTENED FOR EASY COMMAND-LINE OVERRIDE
========================================================================================
    All parameters can now be overridden individually without affecting others.
    Example: --qc_mode final_only --run_report true
    
    IMPORTANT: Place these BEFORE any conditional logic that uses params
========================================================================================
*/

// ============================================================================
// Core pipeline parameters (keep existing ones)
// ============================================================================

// Shared databases are snapshots. storeDir reuses existing outputs even when the
// task script or source URL changes; select a new directory to refresh a database.
if (params.diamond_force || params.gxdb_force || params.getorganelle_force_download || params.mitos_force_download) {
    error 'Database force-download flags are retired. Set the relevant database directory to a new snapshot directory instead.'
}
// Print pipeline header
if (params.containsKey('run_fcs_adaptor')) {
    error '--run_fcs_adaptor is retired. FCS-adaptor and GX are controlled together by the FCS stage settings.'
}
// helpers for the startup banner
def onOff  = { it ? 'Enabled' : 'Disabled' }
def stages = { c, s -> ([c ? 'Contigs' : null, s ? 'Scaffolds' : null].findAll().join(' + ')) ?: 'Disabled' }
def orAuto = { v, src -> (v == null || v == 'auto') ? "auto (${src})" : v.toString() }

log.info """\
    ============================================================
     GENOME ASSEMBLY PIPELINE  ${workflow.manifest.version ?: ''}
    ============================================================
     Run              : ${workflow.runName}${workflow.revision ? "  (${workflow.revision})" : ''}
     Profile          : ${workflow.profile}
     Sample sheet     : ${params.sample_sheet}
     Output dir       : ${params.outdir}
    ------------------------------------------------------------
     purge_dups       : ${onOff(params.run_purge_dups)}
     Pilon polish     : ${onOff(params.run_pilon)}
     Inspector        : ${stages(params.run_inspector_contigs, params.run_inspector_scaffolds)}
     Decontamination  : ${stages(params.run_decon_contigs, params.run_decon_scaffolds)} (GX + adaptor)
     Final FCS audit  : ${onOff(params.run_decon_contigs && params.run_decon_final != false)}
     Scaffold round 2 : ${onOff(params.run_scaffold_round2)}
     Gap filling      : Enabled
     Hi-C contact maps: ${onOff((params.qc_mode ?: 'all_stages').toString().toLowerCase() != 'none' && params.run_final_contact_maps)}
     Pairwise synteny : ${params.run_post_assembly != false && params.run_pairwise_alignments ? params.pairwise_alignment_mode : 'Disabled'}
     Teloclip extend  : ${onOff(params.run_teloclip_extend)}
    ------------------------------------------------------------
     Analysis k-mer   : ${params.kmer_size}
     Genetic code     : ${orAuto(params.mitochondria_genetic_code , 'from taxid')}
     Telomere motif   : ${orAuto(params.telomere_motif, 'from taxid')}
     Haploid genome size: ${orAuto(params.haploid_genome_size, 'from estimate')}
    ============================================================
    """.stripIndent()

/*
========================================================================================
    VALIDATE INPUTS
========================================================================================
*/

if (!params.sample_sheet) {
    exit 1, "Sample sheet not specified! Please provide --sample_sheet"
}
if (params.run_blobtools_evidence) {
    error 'The legacy --run_blobtools_evidence switch is retired. For optional full post-FCS searches use --run_contamination_evidence true with the documented database settings.'
}
if (params.containsKey('pangenome_optional_inputs') && params.pangenome_optional_inputs)
    error 'Remove --pangenome_optional_inputs. Private evidence and Swave now use the current graph and assemblies.'
if (params.containsKey('pangenome_read_qc_reuse') && params.pangenome_read_qc_reuse)
    error 'Remove --pangenome_read_qc_reuse. Read QC uses the current graph and reads with Nextflow -resume.'
// Retired prototypes are not working optional analyses. Keep future scope explicit.
['pangenome_2d_viz','pangenome_private_analysis','pangenome_classify',
 'pangenome_progressive','pangenome_untangle','pangenome_inv_rescue'].each { option ->
    if (params.containsKey(option) && params[option] == true)
        error "--${option} is not supported by this pipeline. See docs/core-interface.md."
}

/*
========================================================================================
    IMPORT FUNCTIONS
========================================================================================
*/
include { parseSampleSheet } from './functions/input_validation.nf'
include { INPUT_PREPARATION } from './workflows/input_preparation.nf'
include { INPUT_TAXONOMY } from './workflows/input_taxonomy.nf'
include { ASSEMBLY_RUN_SUMMARY } from './modules/assembly_run_summary.nf'
include { RUN_PROVENANCE } from './workflows/run_provenance.nf'
include { REPORT_PAINTINGS; MAIN_REPORTING } from './workflows/main_report.nf'
include { CONTAMINATION_REPORTING as CONTIG_CONTAMINATION_REPORTING } from './workflows/contamination_reporting.nf'
include { CONTAMINATION_REPORTING as SCAFFOLD_CONTAMINATION_REPORTING } from './workflows/contamination_reporting.nf'
include { CONTAMINATION_REPORTING as FINAL_CONTAMINATION_REPORTING } from './workflows/contamination_reporting.nf'
include { FCS_OVERVIEW } from './workflows/fcs_overview.nf'
include { FCS_DIAGNOSTICS as CONTIG_FCS_DIAGNOSTICS; FCS_DIAGNOSTICS as SCAFFOLD_FCS_DIAGNOSTICS;
          FCS_DIAGNOSTICS as FINAL_FCS_DIAGNOSTICS } from './workflows/fcs_diagnostics.nf'
include { FCS_FINAL_SCREEN } from './workflows/fcs_final_screen.nf'
include { graphReportPath; rebaseReportMarkdown } from './functions/report_artifacts.nf'
include { ASSEMBLY_ELIGIBILITY } from './modules/assembly_eligibility.nf'
include { SHARED_REFERENCE } from './modules/shared_reference.nf'
include { PSMC_ANALYSIS } from './workflows/psmc.nf'
include { forkHaplotypeMeta } from './functions/meta.nf'

/*
========================================================================================
    IMPORT WORKFLOWS
========================================================================================
*/
include { HIC_QC as HIC_QC_RAW } from './workflows/hic_qc.nf'
include { HIC_QC as HIC_QC_TRIMMED } from './workflows/hic_qc.nf'
include { ONT_READ_QC } from './workflows/ont_read_qc'
include { HIFI_QC } from './workflows/hifi_qc.nf'

// Assembly
include { HIC_SCAFFOLDING } from './workflows/hic_scaffolding.nf'
include { ASSEMBLY_FINISHING } from './workflows/assembly_finishing.nf'
include { READ_PREPARATION } from './workflows/read_preparation.nf'
include { CONTIG_REFINEMENT } from './workflows/contig_refinement.nf'
include { CONTAMINATION_POST_FCS } from './workflows/contamination_post_fcs.nf'
include { RUN_PROVENANCE as CONTIG_RUN_PROVENANCE } from './workflows/run_provenance.nf'
include { CONTIG_ASSEMBLY } from './workflows/contig_assembly.nf'

//Organelle assembly/annotation
include { ORGANELLE } from './workflows/organelle.nf'

//Short-read qc #Hi-C, SSL, TellSeq
include { SHORTREAD_QC as SHORTREAD_QC_RAW }     from './workflows/shortread_qc.nf'
include { SHORTREAD_QC as SHORTREAD_QC_TRIMMED } from './workflows/shortread_qc.nf'

// Assembly QC
include { QC_PHASE } from './workflows/qc_phase.nf'

// DECONTAMINATION MODULAR WORKFLOWS
include { SETUP_DECONTAM_DBS } from './workflows/setup_decontam_dbs.nf'


//Final Visualization
include { FINAL_VIZ } from './workflows/final_viz.nf'
include { FINAL_HIC_MAPS } from './workflows/final_hic_maps.nf'

// Pangenome
include { PANGENOME } from './workflows/pangenome.nf'
include { ASSEMBLY_SV } from './workflows/assembly_sv.nf'

/*
========================================================================================
    IMPORT MODULES
========================================================================================
*/
include { RESOLVE_TAXONOMY } from './modules/resolve_taxonomy.nf'
include { buscoLineageFor; kingdomFlag; organismName; geneticCodeFor; telomereMotifFor; organelleTypesFor; getorganelleRecursionFor; getorganelleKmersFor; getorganelleCoverageFor } from './functions/taxonomy.nf'
include { DOWNLOAD_TAXDUMP } from './modules/download_taxdump.nf'

include { BUILD_MERYL_DB } from './modules/build_meryl_db.nf'

include { FIND_MITO_REFERENCE } from './modules/find_mito_reference.nf'


include { SNAIL_PLOT as SNAIL_PLOT_FINAL } from './modules/snail_plot.nf'
include { DOWNLOAD_BUSCO_DB } from './modules/download_busco_db.nf'
include { FINAL_READ_EVIDENCE } from './workflows/final_read_evidence.nf'
include { REPORTING } from './workflows/reporting.nf'
include { FINALIZE_ASSEMBLY } from './modules/finalize_assembly.nf'
include { HARMONIZE_SCAFFOLDS } from './workflows/harmonize_scaffolds.nf'
include { CHIMERA } from './workflows/chimera.nf'
include { COLLECT_NAME_MAPS } from './modules/collect_name_maps.nf'

// ── helper scripts declared as inputs so edits invalidate the cache ──
ch_compile_qc_script      = file("${projectDir}/r_scripts/compile_qc.R",                         checkIfExists: true)
ch_summary_report_script  = file("${projectDir}/r_scripts/generate_summary_report.R",            checkIfExists: true)
ch_assembly_report_script = file("${projectDir}/py_scripts/generate_assembly_report.py",         checkIfExists: true)
ch_coverage_book_script   = file("${projectDir}/py_scripts/bigwig_genome_book.py",               checkIfExists: true)
ch_tad_book_script        = file("${projectDir}/py_scripts/make_tad_book.py",                    checkIfExists: true)
ch_compartments_script    = file("${projectDir}/py_scripts/plot_compartments_pc1_genomewide.py", checkIfExists: true)
ch_harmonize_script       = file("${projectDir}/py_scripts/harmonize_names.py",                     checkIfExists: true)
/*
========================================================================================
    MAIN WORKFLOW
========================================================================================
*/

// User-run input checkpoint: performs input validation/reporting only.
workflow VALIDATE_INPUTS {
    def validated_inputs = parseSampleSheet(params.sample_sheet, params.hic_readsets)
    def capabilities = validated_inputs.capabilities
    log.info '[INPUT] Enabled branches: ' + capabilities.findAll { key, enabled -> enabled }.keySet().join(', ')
    INPUT_PREPARATION(validated_inputs)
}

workflow {
    
    // ---- run-scope gates, defined once before any use ----
    def qc_mode     = params.qc_mode ?: 'all_stages'
    def qc_on       = ( qc_mode != 'none' )
    def run_all_qc  = qc_on && ( qc_mode != 'final_only' )
    def post_on     = ( params.run_post_assembly != false )
    def chimera_on  = params.chimera_break && params.chimera_break.toString() != 'false'
    def reviewContamination = params.run_contamination_evidence || params.contamination_review
    def finalFcs = params.run_decon_contigs && params.run_decon_final != false
    if (reviewContamination && !params.run_decon_contigs)
        error 'Post-FCS contamination review requires --run_decon_contigs true'
    if (params.run_contamination_evidence) {
        if (params.contamination_search_mode != 'full')
            error 'Heuristic contamination sampling is retired. Optional BlobTools searches support full mode only.'
        def managedProtein = params.contamination_protein_db_root || params.contamination_protein_release ||
            params.contamination_protein_source || params.contamination_protein_sha256
        if (managedProtein && (params.contamination_protein_db_dir || !params.contamination_protein_db_root ||
            !(params.contamination_protein_release?.toString() ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/) ||
            !(params.contamination_protein_format in ['fasta', 'tar']) ||
            (!!params.contamination_protein_source != !!params.contamination_protein_sha256) ||
            (params.contamination_protein_sha256 && !(params.contamination_protein_sha256.toString() ==~ /[a-fA-F0-9]{64}/))))
            error 'Supply a protein DB directory OR a managed protein root/release; custom sources also require SHA256 and fasta/tar format'
        if (!managedProtein && !params.contamination_protein_db_dir)
            error 'Supply --contamination_protein_db_dir or --contamination_protein_db_root and --contamination_protein_release'
        if ((params.contamination_nt_db_root || params.contamination_nt_release) &&
            (params.contamination_nucleotide_db || !params.contamination_nt_db_root ||
             !(params.contamination_nt_release?.toString() ==~ /\d{4}-\d{2}-\d{2}/)))
            error 'Supply a nucleotide DB prefix or a managed nt root and release date (YYYY-MM-DD)'
        if (params.contamination_targeted_blastn && !(params.contamination_nt_db_root || params.contamination_nucleotide_db))
            error 'Contamination targeted BLASTN requires a nucleotide database'
    }

    // Parse sample sheet -> per-sample tuple(meta, reads)
    def validated_inputs = parseSampleSheet(params.sample_sheet, params.hic_readsets)
    def capabilities = validated_inputs.capabilities
    log.info '[INPUT] Enabled branches: ' + capabilities.findAll { key, enabled -> enabled }.keySet().join(', ')
    INPUT_PREPARATION(validated_inputs)
    ch_input = INPUT_PREPARATION.out.samples
    ch_input_status = INPUT_PREPARATION.out.status

    ch_versions = Channel.empty()
    ch_gxdb_dir = Channel.empty()

    // ── Ensure the NCBI taxdump once, up front. Idempotent: the module skips the download
    //    when names.dmp/nodes.dmp are already present at the target path. Needed by
    //    RESOLVE_TAXONOMY and (when enabled) the decon evidence branch.
    DOWNLOAD_TAXDUMP(
        Channel.value( file(params.diamond_taxdump_dir) ),
        Channel.value( (params.diamond_force ?: false) as boolean )
    )
    ch_taxdump     = DOWNLOAD_TAXDUMP.out.taxdump_dir
    INPUT_TAXONOMY(ch_input, ch_taxdump)
    ch_input = INPUT_TAXONOMY.out.samples
    ch_declared_assemblies = ch_input.map { meta, reads -> tuple(meta.sample, meta) }
    // Keep ploidy/size overrides on side channels, outside expensive task metadata.
    ch_ploidy_by_sample = ch_input.map { meta, reads -> tuple(meta.sample, (meta.ploidy ?: (meta.n_hap ?: 2))) }
    ch_hgsize_by_sample = ch_input.map { meta, reads -> tuple(meta.sample, meta.haploid_genome_size) }
    ch_input = ch_input.map { meta, reads -> tuple(meta.findAll { k, v -> !(k in ['ploidy', 'haploid_genome_size']) }, reads) }

    // ── 4b-i: resolve organism taxonomy (taxid -> name / kingdom / BUSCO lineage) ──
    RESOLVE_TAXONOMY(
        ch_input
            .map    { meta, reads -> meta.taxid }
            .filter { it != null }
            .unique()
            .combine( ch_taxdump )          // pair each distinct taxid with the taxdump
    )

    ch_taxonomy = RESOLVE_TAXONOMY.out.tsv
        .map { taxid, tsv -> tsv }
        .splitCsv(sep: '\t', header: true)
        .map { row ->
            tuple(row.taxid.toString(),
                  [ name          : organismName(row),
                    kingdom       : kingdomFlag(row),
                    busco_lineage : buscoLineageFor(row),
                    genetic_code  : geneticCodeFor(row),
                    telomere_motif: telomereMotifFor(row) ]) }

    // Per-sample identity side-channel: (sample, {taxid, name, kingdom, busco_lineage}).
    ch_sample_identity = ch_input
        .map { meta, reads -> tuple(meta.taxid?.toString(), meta.sample, meta.species) }
        .filter { taxid, sample, override -> taxid != null }
        .combine(ch_taxonomy, by: 0)                       // many samples per taxid
        .map { taxid, sample, override, tax ->
            tuple(sample, [ taxid         : taxid,
                            name          : override ?: tax.name,
                            kingdom       : tax.kingdom,
                            busco_lineage : tax.busco_lineage,
                            genetic_code  : (params.mitochondria_genetic_code ?: tax.genetic_code),
                            telomere_motif: (params.telomere_motif        ?: tax.telomere_motif) ]) }

    ch_sample_identity.subscribe { sample, tax ->
        log.info "  resolved '${sample}': taxid=${tax.taxid}  name='${tax.name}'  kingdom=${tax.kingdom}  busco=${tax.busco_lineage}  gcode=${tax.genetic_code}  telo=${tax.telomere_motif}"
    }

    // Per-taxid resolved mito genetic code (param override wins over taxonomy-derived).
    ch_gcode_by_taxid = ch_taxonomy
        .map { taxid, tax -> tuple(taxid, (params.mitochondria_genetic_code ?: tax.genetic_code)) }

    // Per-taxid resolved telomere motif (param override wins over taxonomy-derived).
    ch_telo_by_taxid = ch_taxonomy
        .map { taxid, tax -> tuple(taxid, (params.telomere_motif ?: tax.telomere_motif)) }

    // Per-taxid organelle-assembly specs for GetOrganelle (short-read path). Types from the
    // resolved kingdom (plant => plastid + mito; else mito); per-organelle -R/-k/coverage
    // defaults from the taxonomy helpers, each param-overridable. Side-channel (not meta), so
    // tuning these re-runs only GetOrganelle.
    ch_organelle_by_taxid = ch_taxonomy
        .map { taxid, tax ->
            def types = params.getorganelle_organelle_types
                            ? params.getorganelle_organelle_types.tokenize(',')*.trim()
                            : organelleTypesFor(tax)
            def specs = types.collect { t ->
                [ type      : t,
                  recursion : (params.getorganelle_recursion ?: getorganelleRecursionFor(t)),
                  kmers     : (params.getorganelle_kmers     ?: getorganelleKmersFor(t)),
                  coverage  : (params.getorganelle_coverage  ?: getorganelleCoverageFor(t)),
                  word_size : params.getorganelle_word_size ]
            }
            tuple(taxid, specs)
        }

    // Bundled per-sample hifiasm inputs: telomere motif (from resolved identity), organism ploidy,
    // and the haploid-size override. One join-by-sample instead of three separate side inputs.
    ch_hifiasm_traits = ch_sample_identity
        .map { sample, id -> tuple(sample, id.telomere_motif) }
        .join( ch_ploidy_by_sample )
        .join( ch_hgsize_by_sample )
        .map { sample, telo, ploidy, hg -> tuple(sample, [ telomere_motif: telo, ploidy: ploidy, haploid_genome_size: hg ]) }

    /*
    ========================================================================================
        STEP 0: Setup Decontamination Databases (if enabled) & BUSCO Database
        Runs in parallel with BAM conversion and assembly
        Only executes if decontamination is requested
    ========================================================================================
    */
    if (params.run_decon_contigs || (capabilities.scaffold && params.run_decon_scaffolds)) {
        SETUP_DECONTAM_DBS()
        ch_gxdb_dir = SETUP_DECONTAM_DBS.out.gxdb_dir
    }
    
    // BUSCO databases — one download per DISTINCT lineage across all samples
    // (storeDir dedupes; the per-lineage tasks run in parallel).
    ch_busco_lineages = ch_taxonomy
        .filter { qc_on }
        .map { taxid, tax -> tax.busco_lineage }
        .unique()
    ch_busco_downloads = Channel.empty()
    if (qc_on) {
        DOWNLOAD_BUSCO_DB(ch_busco_lineages)
        ch_busco_downloads = DOWNLOAD_BUSCO_DB.out.db
    }

    // ch_busco_db is now a VALUE-channel MAP:  taxid -> busco_lineage (a String).
    //   * value channel  -> broadcasts unchanged to all 13 ASSEMBLY_QC calls
    //   * the .combine on DOWNLOAD_BUSCO_DB.out forces each lineage to finish
    //     downloading before BUSCO reads it from the shared --download_path
    //   * .reduce collapses to ONE map, so the channel emits once (after all
    //     downloads) and broadcasts; multiplicity is what would otherwise break
    //     the fan-out to 13 subworkflow calls.
    // NOTE: many taxids can share one lineage -> combine(by:0) (one-to-many), NOT join.
    ch_busco_db = ch_taxonomy
        .map { taxid, tax -> tuple(tax.busco_lineage, taxid) }
        .combine( ch_busco_downloads.map { db -> tuple(db.name, db) }, by: 0 )
        .map { lineage, taxid, db -> [ (taxid): lineage ] }
        .reduce([:]) { acc, m -> acc + m }
        .map { m -> m.sort { a, b -> a.key <=> b.key } }        // deterministic key order -> stable cache hash

    /*
    ========================================================================================
        STEP 0b: Find Closest Mitochondrial Reference (NCBI)
        Runs at pipeline start — no dependencies on reads or assembly
    ========================================================================================
    */
    // Mito reference per DISTINCT resolved species name, among HiFi samples only
    // (short-read samples use mitofinder / the organelle `other` branch — no MitoHiFi ref).
    // Runs after taxonomy resolution now (was a global no-dependency call).
    ch_mito_ref_todo = ch_input
        .filter { meta, reads -> meta.hifi && meta.mito_tool != 'none' }
        .map    { meta, reads -> tuple(meta.taxid?.toString(), meta.sample) }
        .filter { taxid, sample -> taxid != null }
        .combine( ch_taxonomy, by: 0 )                 // (taxid, sample, tax) — many samples per taxid
        .map    { taxid, sample, tax -> tuple(taxid, tax.name) }
        .filter { taxid, name -> name != null }        // no resolved name -> no reference
        .unique()                                      // distinct (taxid, name)
    ch_mito_ref_by_taxid = Channel.empty()
    if (capabilities.hifi) {
        FIND_MITO_REFERENCE(ch_mito_ref_todo)
        // Per-taxid reference for the organelle step: (taxid, ref_fasta, ref_gb).
        ch_mito_ref_by_taxid = FIND_MITO_REFERENCE.out.ref_fasta
            .join(FIND_MITO_REFERENCE.out.ref_gb)
    }

    /*
    ========================================================================================
        STEPS 1-3: Prepare reads and estimate genome size
    ========================================================================================
    */
    
    // External purging is downstream of ONT assembly and PMAT. Keep the
    // original unpurged metadata for their task hashes, even on a purge trial.
    def ontPurges = validated_inputs.samples.findAll { m, r -> m.ont && m.dedup == 'purge_dups' }
        .collect { m, r -> m.sample }.toSet()
    ch_prep_input = ch_input.map { m, reads ->
        tuple(ontPurges.contains(m.sample) ? m + [dedup:'none'] : m, reads)
    }
    READ_PREPARATION(ch_prep_input, ch_ploidy_by_sample, capabilities)
    ch_reads_all = READ_PREPARATION.out.reads
    ch_qc_reads = READ_PREPARATION.out.qc_reads
    ch_shortread_reads = READ_PREPARATION.out.shortread
    ch_versions = ch_versions.mix(READ_PREPARATION.out.versions)


    /*
    ========================================================================================
        STEP 4: Assemble contigs — assembler selector (hifiasm | spades)
        hifiasm: HiFi or ONT with optional Hi-C -> primary or hap1 + hap2
        spades:  PE short reads -> one collapsed 'primary' assembly
    ========================================================================================
    */

    CONTIG_ASSEMBLY(
        ch_reads_all,
        ch_hifiasm_traits,
        READ_PREPARATION.out.genome_size.map { meta, f -> tuple(meta.sample, f) }, capabilities
    )
    ch_versions = ch_versions.mix(CONTIG_ASSEMBLY.out.versions)

    // Only PMAT2 waits for the nuclear corrected reads. Raw junction reads
    // and short-read organelle graphs can be prepared concurrently.
    ORGANELLE(
        ch_reads_all.map { meta, hifi_fastq, hic1, hic2, sr1, sr2 -> tuple(meta, hifi_fastq, sr1, sr2) },
        ch_mito_ref_by_taxid,
        ch_gcode_by_taxid,
        ch_organelle_by_taxid, capabilities, ch_sample_identity, READ_PREPARATION.out.genome_size,
        CONTIG_ASSEMBLY.out.corrected_ont
    )
    ch_versions = ch_versions.mix(ORGANELLE.out.versions)

    // Fork sample-level assembly into per-hap contigs: diploid -> hap1+hap2, haploid/spades -> one primary.
    CONTIG_ASSEMBLY.out.assemblies
        .flatMap { meta, fastas ->
            def strategy = ontPurges.contains(meta.sample) ? meta + [dedup:'purge_dups'] : meta
            def hmetas = forkHaplotypeMeta(strategy)           // [hap1, hap2]  or  [primary]
            def fs = (fastas instanceof List) ? fastas.sort { it.name } : [fastas]
            if (fs.size() != hmetas.size()) error "${meta.sample}: expected ${hmetas.size()} assembly files, received ${fs.size()}"
            [hmetas, fs].transpose().collect { hm, fa -> tuple(hm, fa) }
        }
        .set { ch_contigs }                                // per-haplotype tuple(meta, fasta)

    /*
    ====================================================================================
        STEP 4a: Remove Organelle Contigs from Nuclear Assemblies (mito + plastid)
        Runs on ALL contigs (HiFi and short-read), each baited by that sample's own
        organelle assemblies (ORGANELLE.out.assemblies). Samples that produced no organelle
        pass through untouched. The filtered contigs are then forked by read type into the
        HiFi and short-read conditioning paths.
    ====================================================================================
    */
    // Per-sample bait = ALL organelle assemblies for that sample (mito + plastid), emitted
    // one-per-sample by ORGANELLE with branch-local gathers (see workflows/organelle.nf) so
    // one sample can't stall the rest. An empty bait list means the sample produced no
    // organelle: those bypass FILTER_ORGANELLE untouched, so a failed organelle assembly
    // still can't drop a whole nuclear assembly.
    CONTIG_REFINEMENT(ch_contigs, ORGANELLE.out.baits, READ_PREPARATION.out.long_reads,
        ch_shortread_reads, ch_gxdb_dir, capabilities)
    ch_decontaminated_contigs = CONTIG_REFINEMENT.out.assembly
    ch_organelle_filtered = CONTIG_REFINEMENT.out.organelle_filtered
    ch_shortread_conditioned = CONTIG_REFINEMENT.out.shortread_conditioned
    ch_versions = ch_versions.mix(CONTIG_REFINEMENT.out.versions)
    postFcsMapping = Channel.empty()
    postFcsReviews = Channel.empty()
    postFcsDiagnostics = Channel.empty()
    contigFcsMetrics = Channel.empty()
    if(params.run_decon_contigs) {
        CONTIG_FCS_DIAGNOSTICS(CONTIG_REFINEMENT.out.fcs_input,CONTIG_REFINEMENT.out.fcs_taxonomy,
            ch_qc_reads,'contig',Channel.empty(),false)
        contigFcsMetrics = CONTIG_FCS_DIAGNOSTICS.out.metrics
        ch_versions = ch_versions.mix(CONTIG_FCS_DIAGNOSTICS.out.versions)
    }
    if (reviewContamination) {
        CONTAMINATION_POST_FCS(ch_decontaminated_contigs, ch_qc_reads, ch_taxdump)
        ch_decontaminated_contigs = CONTAMINATION_POST_FCS.out.assembly
        postFcsMapping = CONTAMINATION_POST_FCS.out.mapping_qc
        postFcsReviews = CONTAMINATION_POST_FCS.out.review
        postFcsDiagnostics = CONTAMINATION_POST_FCS.out.diagnostics
        ch_versions = ch_versions.mix(CONTAMINATION_POST_FCS.out.versions)
    }
    CONTIG_CONTAMINATION_REPORTING(CONTIG_REFINEMENT.out.assembly,
        CONTIG_REFINEMENT.out.fcs_actions, CONTIG_REFINEMENT.out.fcs_taxonomy,
        CONTIG_REFINEMENT.out.fcs_contaminants, postFcsReviews, postFcsDiagnostics,
        'contig', params.run_decon_contigs, params.run_contamination_evidence,
        contigFcsMetrics, CONTIG_REFINEMENT.out.adaptor_report)
    ch_contamination_reports = CONTIG_CONTAMINATION_REPORTING.out.report
    ch_fcs_report_tables = CONTIG_CONTAMINATION_REPORTING.out.tables
    if (params.stop_after_contig_review) {
        CONTIG_RUN_PROVENANCE(ch_versions)
        log.info '[INFO] Finishing at the contig stage'
        return
    }
    HIC_SCAFFOLDING(ch_decontaminated_contigs, READ_PREPARATION.out.hifi,
        READ_PREPARATION.out.hic, ch_telo_by_taxid, ch_gxdb_dir, capabilities)
    ch_final_assembly = HIC_SCAFFOLDING.out.assembly
    ch_shortread_finished = HIC_SCAFFOLDING.out.shortread
    ch_final_scaffolds_round2 = HIC_SCAFFOLDING.out.round2
    ch_scaffold_round2_agp = HIC_SCAFFOLDING.out.round2_agp
    ch_all_bam_metrics = HIC_SCAFFOLDING.out.bam_metrics
    ch_all_pairs_metrics = HIC_SCAFFOLDING.out.pairs_metrics
    ch_versions = ch_versions.mix(HIC_SCAFFOLDING.out.versions)
    if (params.run_decon_scaffolds) {
        SCAFFOLD_FCS_DIAGNOSTICS(HIC_SCAFFOLDING.out.fcs_input,HIC_SCAFFOLDING.out.fcs_taxonomy,
            ch_qc_reads,'scaffold',Channel.empty(),false)
        ch_versions = ch_versions.mix(SCAFFOLD_FCS_DIAGNOSTICS.out.versions)
        SCAFFOLD_CONTAMINATION_REPORTING(HIC_SCAFFOLDING.out.decontaminated,
            HIC_SCAFFOLDING.out.fcs_actions, HIC_SCAFFOLDING.out.fcs_taxonomy,
            HIC_SCAFFOLDING.out.fcs_contaminants, Channel.empty(), Channel.empty(),
            'scaffold', true, false,SCAFFOLD_FCS_DIAGNOSTICS.out.metrics,HIC_SCAFFOLDING.out.adaptor_report)
        ch_contamination_reports = ch_contamination_reports.mix(SCAFFOLD_CONTAMINATION_REPORTING.out.report)
    }
    // =========================================================================
    //  HARMONIZATION / CHIMERA ASSESSMENT - before sequence finishing
    // =========================================================================
    // Harmonize scaffold names across same-species long-read assemblies (>= 2) before
    // finalizing, so homologous chromosomes share names and FINAL_VIZ inherits them.
    // Short-read assemblies are never harmonized (harmonize_scaffolds.nf branches them out),
    // and mixing them into the INPUT here would hold its cross-sample groupTuple open until
    // the short-read path finished -- blocking FINALIZE and everything after it for every
    // long-read assembly. They bypass it and rejoin at the output with the same sentinel.
    HARMONIZE_SCAFFOLDS(ch_final_assembly, ch_harmonize_script, capabilities)
    ch_versions = ch_versions.mix(HARMONIZE_SCAFFOLDS.out.versions)

    // ---- break chimeric scaffolds, if asked -------------------------------------------
    // Between harmonization and finalization, and that is the only possible place:
    // harmonization emits a name MAP and FINALIZE_ASSEMBLY applies it, so this is the last
    // point at which the FASTA is in original coordinates and the composite is one record,
    // and the first at which the concordance vote exists to justify cutting it.
    //
    // ---- chimeric scaffold detection, confirmation and repair ------------------------
    // Lifted into workflows/chimera.nf: main.nf exceeded Groovy's 65,535-character
    // compiled-unit limit. Workflow nesting is part of task identity.
    //
    // Detection runs whenever harmonization did, independently of chimera_break -- the
    // candidates and called joins are the evidence a cut is justified by, and they are worth
    // having on a run that cuts nothing. Breaking is gated separately inside.
    CHIMERA(
        HARMONIZE_SCAFFOLDS.out.assemblies,
        ch_shortread_finished,
        HIC_SCAFFOLDING.out.evidence_agp,
        HARMONIZE_SCAFFOLDS.out.reference_id,
        HARMONIZE_SCAFFOLDS.out.quality,
        HIC_SCAFFOLDING.out.evidence_pairs,
        HIC_SCAFFOLDING.out.evidence_inputs,
        CONTIG_ASSEMBLY.out.native_graphs,
        ch_telo_by_taxid,
        READ_PREPARATION.out.hifi, capabilities )
    ch_versions = ch_versions.mix(CHIMERA.out.versions)

    // ch_pre_finalize is emitted rather than assigned here: its default carries the
    // short-read-only branch (no harmonization name map), and separating that default from
    // the BREAK_CHIMERAS override is what previously dropped those assemblies silently.
    ASSEMBLY_FINISHING(CHIMERA.out.pre_finalize, READ_PREPARATION.out.hifi,
        ch_telo_by_taxid, capabilities)
    ch_versions = ch_versions.mix(ASSEMBLY_FINISHING.out.versions)
    ch_teloclip_stats_for_report = ASSEMBLY_FINISHING.out.teloclip_stats
    ch_pre_finalize = ASSEMBLY_FINISHING.out.assemblies

    FINALIZE_ASSEMBLY(ch_pre_finalize)
    ch_final_fcs_actions = Channel.empty()
    ch_final_fcs_taxonomy = Channel.empty()
    ch_final_adaptor = Channel.empty()
    ch_finalized_assembly = FINALIZE_ASSEMBLY.out.assembly
    if(finalFcs) {
        FCS_FINAL_SCREEN(FINALIZE_ASSEMBLY.out.assembly,ch_gxdb_dir)
        ch_final_fcs_actions = FCS_FINAL_SCREEN.out.action_report
        ch_final_fcs_taxonomy = FCS_FINAL_SCREEN.out.taxonomy_report
        ch_final_adaptor = FCS_FINAL_SCREEN.out.adaptor_report
        ch_finalized_assembly = FCS_FINAL_SCREEN.out.assembly
        ch_versions = ch_versions.mix(FCS_FINAL_SCREEN.out.versions)
    }
    COLLECT_NAME_MAPS(FINALIZE_ASSEMBLY.out.name_map.map { meta, nm -> nm }.collect())
    ch_name_map_for_report = COLLECT_NAME_MAPS.out.map.ifEmpty(file('NO_NAMEMAP'))
    // Side-channel identities do not enter expensive upstream task metadata.
    ch_expected_assemblies = ch_declared_assemblies.join(ch_sample_identity)
        .map { sample, meta, tax ->
            [sample: sample, taxid: tax.taxid.toString(), species: tax.name,
             assembler: meta.assembler, ploidy: meta.ploidy as int, n_hap: meta.n_hap as int,
             hic_phasing: meta.hic && params.hifiasm_use_hic && meta.n_hap == 2]
        }.collect(flat: false)
    ch_finalized_with_fai = ch_finalized_assembly.join(FINALIZE_ASSEMBLY.out.fai)
    ASSEMBLY_ELIGIBILITY(ch_expected_assemblies,
        ch_finalized_with_fai.collect(flat: false).map { records ->
            def ordered = records.sort { a, b -> a[0].id <=> b[0].id }
            tuple(ordered.collect { meta, fa, fai ->
                [meta: meta, fasta: fa.toString(), fai: fai.toString(), fai_name: fai.name]
            }, ordered.collect { meta, fa, fai -> fai })
        },
        HARMONIZE_SCAFFOLDS.out.reference_id.toList(),
        file("${projectDir}/py_scripts/assembly_eligibility.py", checkIfExists: true),
        file("${projectDir}/py_scripts/harmonize_names.py", checkIfExists: true))
    // Always record real final reference identities, including singleton/graph-off runs.
    SHARED_REFERENCE(ASSEMBLY_ELIGIBILITY.out.manifest.flatMap { manifest ->
        new groovy.json.JsonSlurper().parse(manifest).linear_references.collect { selection ->
            tuple(selection.taxid, selection, file(selection.fasta, checkIfExists: true),
                  file(selection.fai, checkIfExists: true))
        }
    }, file("${projectDir}/py_scripts/shared_reference.py", checkIfExists: true),
       file("${projectDir}/py_scripts/pangenome_input_audit.py", checkIfExists: true))
    PSMC_ANALYSIS(ASSEMBLY_ELIGIBILITY.out.manifest,READ_PREPARATION.out.hifi)
    ch_versions = ch_versions.mix(PSMC_ANALYSIS.out.versions)
    ASSEMBLY_RUN_SUMMARY(ch_input_status,
        ch_finalized_assembly.map { meta, fa -> [sample: meta.sample, id: meta.id, name: fa.name] }.collect(flat: false),
        CHIMERA.out.coordinate_report, ASSEMBLY_ELIGIBILITY.out.report, CHIMERA.out.report)

    /*
    ========================================================================================
        BUILD MERYL DATABASE (Once per sample)
        Runs in parallel with trimming and assembly
        Reused across ALL assembly QC steps for dramatic speedup
    ========================================================================================
    */
    ch_meryl_db = Channel.empty()
    def privateOn = params.run_pangenome && !params.pangenome_validate_only && params.pangenome_private_evidence
    if (qc_on || privateOn) {
        // With assembly QC disabled, count only contributor HiFi reads for eligible graphs.
        merylInputs = READ_PREPARATION.out.kmer_reads
        if (!qc_on) {
            merylInputs = ASSEMBLY_ELIGIBILITY.out.manifest.flatMap { manifest ->
                new groovy.json.JsonSlurper().parse(manifest).cohorts.findAll { it.ready }
                    .collectMany { it.members.collect { member -> member.sample.toString() } }.unique()
            }.map { sample -> tuple(sample, true) }
             .join(READ_PREPARATION.out.hifi.map { meta, reads -> tuple(meta.sample.toString(), meta, reads) })
             .map { sample, selected, meta, reads -> tuple(meta, reads) }
        }
        BUILD_MERYL_DB(merylInputs)
        ch_meryl_db = BUILD_MERYL_DB.out.meryl_db
        ch_versions = ch_versions.mix(BUILD_MERYL_DB.out.versions)
    }

    // resolved organism name per taxid (RESOLVE_TAXONOMY -> ch_taxonomy; tax.name is the
    // Species names are derived from each sample's resolved taxonomy.)
    ch_species_by_taxid = ch_taxonomy.map { taxid, tax -> tuple(taxid.toString(), tax.name) }

    PANGENOME(ASSEMBLY_ELIGIBILITY.out.manifest, READ_PREPARATION.out.hifi, ch_meryl_db)
    ASSEMBLY_SV(ASSEMBLY_ELIGIBILITY.out.manifest)
    ch_versions = ch_versions.mix(ASSEMBLY_SV.out.versions)
    ch_versions = ch_versions.mix(PANGENOME.out.versions)

    ch_pangenome_report_for_report = PANGENOME.out.report
        .toList()
        .flatMap { rows ->
            rows ? ['## Pangenome\n\n' + rows.sort { a,b ->
                a[0].toString() <=> b[0].toString() ?: a[1].name <=> b[1].name
            }.collect { taxid,md -> "### Taxid ${taxid}: ${md.name}\n\n" + rebaseReportMarkdown(md.text,graphReportPath(taxid,md.name)) }.join('\n\n')] : []
        }
        .collectFile(name:'pangenome_report.md',newLine:true)
        .ifEmpty(file("${projectDir}/assets/NO_PANGENOME",checkIfExists:true))

    /*
    ========================================================================================
        STEP 14: Finalization
    ========================================================================================
    */
    // Final Hi-C evidence belongs to QC in both final_only and all_stages mode.
    // Optional contact-map plotting can be disabled without losing its QC metrics.
    ch_final_contact_maps = Channel.empty()
    if (qc_on && capabilities.hic) {
        FINAL_HIC_MAPS(
            ch_finalized_assembly,
            READ_PREPARATION.out.hic,
            ch_compartments_script,
            ch_tad_book_script,
            post_on
        )
        ch_all_bam_metrics   = ch_all_bam_metrics.mix(FINAL_HIC_MAPS.out.bam_metrics)
        ch_all_pairs_metrics = ch_all_pairs_metrics.mix(FINAL_HIC_MAPS.out.pairs_metrics)
        ch_final_contact_maps = FINAL_HIC_MAPS.out.contact_maps
        ch_versions = ch_versions.mix(FINAL_HIC_MAPS.out.versions)
    }

    ch_finalized_assembly
        .map { meta, fa -> tuple(meta.taxid?.toString(), meta.id, fa) }
        .combine( ch_telo_by_taxid, by: 0 )
        .map { taxid, id, fa, telo -> tuple(id, fa, telo) }
        .set { ch_final_by_id_telo }

    // 3. Dotplots of final assemblies vs each other (hap1 vs hap2)
    /*
    ========================================================================================
        PAIRWISE GENOME ALIGNMENTS
        Generates all pairwise alignments for dotplot visualization grid
    ========================================================================================
    */
    // Defaulted BEFORE the branch: a variable assigned only inside an if-block is not
    // visible after it in a workflow body. That is the "No such variable" failure the
    // chimera wiring hit, and these two are read by REPORTING further down.
    ch_pairwise_summary    = Channel.empty()
    ch_telomere_for_report = Channel.empty()
    ch_viz_dotplot         = Channel.empty()
    ch_viz_riparian        = Channel.empty()
    ch_viz_tidk            = Channel.empty()

    if (post_on) {
        FINAL_VIZ(ch_finalized_with_fai, ch_final_by_id_telo)
        ch_versions            = ch_versions.mix(FINAL_VIZ.out.versions)
        ch_pairwise_summary    = FINAL_VIZ.out.pairwise_summary
        ch_telomere_for_report = FINAL_VIZ.out.telomere_summary
        ch_viz_dotplot         = FINAL_VIZ.out.dotplot
        ch_viz_riparian        = FINAL_VIZ.out.riparian
        ch_viz_tidk            = FINAL_VIZ.out.tidk_plot
    }
    else {
        log.info "[INFO] run_post_assembly = false: skipping FINAL_VIZ"
    }

    // 6. NCBI output files for GenBank submission (if enabled)
    
    /*
    ========================================================================================
        QC Steps
    ========================================================================================
    */

    /*
    ========================================================================================
        Sequencing QC
    ========================================================================================
    */
    /*
    ========================================================================================
        QC Raw Hi-C Reads
    ========================================================================================
    */
    // Register only read-QC branches supported by accepted inputs.
    if (qc_on && capabilities.hic) {
        HIC_QC_RAW(READ_PREPARATION.out.hic_raw, "raw")
        HIC_QC_TRIMMED(READ_PREPARATION.out.hic_trimmed, "trimmed")
        ch_versions = ch_versions.mix(HIC_QC_RAW.out.versions)
    }
    if (qc_on && capabilities.ont && params.run_ont_qc) {
        ONT_READ_QC(ch_input, ch_declared_assemblies, READ_PREPARATION.out.genome_results,
            READ_PREPARATION.out.fastp, validated_inputs.samples.count { it[0].ont == true })
    }
    if (qc_on && capabilities.hifi) {
        HIFI_QC(READ_PREPARATION.out.hifi)
        ch_versions = ch_versions.mix(HIFI_QC.out.versions)
    }
    if (qc_on && capabilities.shortread) {
        SHORTREAD_QC_RAW(ch_input.filter { meta, reads -> meta.shortread }
            .map { meta, reads -> tuple(meta, reads.sr_r1, reads.sr_r2) }, "raw")
        ch_versions = ch_versions.mix(SHORTREAD_QC_RAW.out.versions)
        if (params.run_shortread_trim) {
            SHORTREAD_QC_TRIMMED(READ_PREPARATION.out.shortread, "trimmed")
        }
    }
    /*
    ========================================================================================
        Assembly QC
    ========================================================================================
    */

    // Stage every checkpoint's per-hap assembly into one labeled channel for QC_PHASE.
    // Guards below decide which stages are QC'd (lifted from the old per-call ifs); 'final' is unconditional.
    ch_staged_assemblies = Channel.empty()
    if (run_all_qc) ch_staged_assemblies = ch_staged_assemblies.mix( ch_contigs.map { m, f -> tuple(m, 'initial', f) } )
    if (run_all_qc) ch_staged_assemblies = ch_staged_assemblies.mix( ch_organelle_filtered.map { m, f -> tuple(m, 'organelle_filtered', f) } )
    if (run_all_qc) ch_staged_assemblies = ch_staged_assemblies.mix( CONTIG_REFINEMENT.out.purged.map { m, f -> tuple(m, 'purged', f) } )
    if (run_all_qc) ch_staged_assemblies = ch_staged_assemblies.mix( ch_shortread_conditioned.map { m, f -> tuple(m, 'redundans', f) } )
    if (run_all_qc && params.run_inspector_contigs) ch_staged_assemblies = ch_staged_assemblies.mix( CONTIG_REFINEMENT.out.corrected.map { m, f -> tuple(m, 'contig_corrected', f) } )
    if (run_all_qc && params.run_decon_contigs) ch_staged_assemblies = ch_staged_assemblies.mix( CONTIG_REFINEMENT.out.decontaminated.map { m, f -> tuple(m, 'contig_decontam', f) } )
    if (run_all_qc) ch_staged_assemblies = ch_staged_assemblies.mix( HIC_SCAFFOLDING.out.round1.map { m, f -> tuple(m, 'scaffold', f) } )
    if (run_all_qc && params.run_inspector_scaffolds) ch_staged_assemblies = ch_staged_assemblies.mix( HIC_SCAFFOLDING.out.corrected.map { m, f -> tuple(m, 'scaffold_corrected', f) } )
    if (run_all_qc && params.run_decon_scaffolds) ch_staged_assemblies = ch_staged_assemblies.mix( HIC_SCAFFOLDING.out.decontaminated.map { m, f -> tuple(m, 'scaffold_decontam', f) } )
    if (run_all_qc && params.run_scaffold_round2) ch_staged_assemblies = ch_staged_assemblies.mix( ch_final_scaffolds_round2.map { m, f -> tuple(m, 'scaffold_round2', f) } )
    if (run_all_qc) ch_staged_assemblies = ch_staged_assemblies.mix( ASSEMBLY_FINISHING.out.filled.map { m, f -> tuple(m, 'gap_filled', f) } )
    if (run_all_qc && params.run_teloclip_extend) ch_staged_assemblies = ch_staged_assemblies.mix( ASSEMBLY_FINISHING.out.extended.map { m, f -> tuple(m, 'teloclip', f) } )
    // QC the complete sample at the post-cut checkpoint, including uncut sisters.
    // ASSEMBLY_QC groups by n_hap: passing only a cut haplotype silently loses
    // QUAST, Merqury and the combined summary when its sister was retained.
    if (run_all_qc && chimera_on) {
        ch_cut_samples = CHIMERA.out.broken.map { m, f, nm -> tuple(m.sample, true) }.unique()
        ch_post_cut_qc = CHIMERA.out.pre_finalize
            .map { m, f, nm -> tuple(m.sample, m, f) }
            .combine(ch_cut_samples, by: 0)
            .map { sample, m, f, changed -> tuple(m, 'chimera_broken', f) }
        ch_staged_assemblies = ch_staged_assemblies.mix(ch_post_cut_qc)
    }
    if (qc_on) ch_staged_assemblies = ch_staged_assemblies.mix( ch_finalized_assembly.map { m, f -> tuple(m, 'final', f) } )

    // Everything derived from QC_PHASE goes with it: ch_final_busco, ch_final_busco_table,
    // SNAIL_PLOT_FINAL (which joins the BUSCO full table) and REPORTING's metrics/plots.
    ch_final_busco       = Channel.empty()
    ch_final_busco_table = Channel.empty()
    ch_qc_metrics        = Channel.empty()
    ch_qc_plots          = Channel.empty()
    ch_qc_report_html    = Channel.empty()

    if (qc_on) {
    QC_PHASE(
        ch_staged_assemblies,
        ch_qc_reads,
        ch_meryl_db,
        ch_busco_db,
        ch_all_bam_metrics,
        ch_all_pairs_metrics,
        ch_compile_qc_script,
        ch_assembly_report_script, capabilities, postFcsMapping
    )
    ch_versions = ch_versions.mix(QC_PHASE.out.versions)
    }
    else {
        log.info "[INFO] qc_mode = 'none': skipping QC_PHASE and everything derived from it"
    }
    if(finalFcs) {
        FINAL_FCS_DIAGNOSTICS(ch_finalized_assembly,ch_final_fcs_taxonomy,ch_qc_reads,'final',
            qc_on ? QC_PHASE.out.final_mapping : Channel.empty(),qc_on)
        ch_versions = ch_versions.mix(FINAL_FCS_DIAGNOSTICS.out.versions)
        FINAL_CONTAMINATION_REPORTING(ch_finalized_assembly,ch_final_fcs_actions,ch_final_fcs_taxonomy,
            Channel.empty(),Channel.empty(),Channel.empty(),'final',true,false,
            FINAL_FCS_DIAGNOSTICS.out.metrics,ch_final_adaptor)
        ch_contamination_reports = ch_contamination_reports.mix(FINAL_CONTAMINATION_REPORTING.out.report)
        ch_fcs_report_tables = ch_fcs_report_tables.mix(FINAL_CONTAMINATION_REPORTING.out.tables)
    }
    if(params.run_decon_contigs) {
        FCS_OVERVIEW(ch_fcs_report_tables)
        ch_contamination_reports = ch_contamination_reports.mix(FCS_OVERVIEW.out.report)
    }

    /*
    ========================================================================================
        Generate Optional Decontamination Evidence
    ========================================================================================
    */
    // BlobTools evidence remains unsupported pending its separate rebuild.

    // Guarded where they stand rather than by extending the QC_PHASE block: the span
    // between them contains the scaffold decontamination report branch, which is not a QC
    // artifact and must not become conditional on qc_mode. The Channel.empty() defaults
    // above stand when QC is off.
    if (qc_on) {
        ch_final_busco       = QC_PHASE.out.final_busco
        ch_qc_metrics        = QC_PHASE.out.metrics
        ch_qc_plots          = QC_PHASE.out.plots
        ch_qc_report_html    = QC_PHASE.out.report_html
    }

    /*
    ========================================================================================
    SNAIL PLOTS FOR FINAL ASSEMBLIES
    ========================================================================================
    */
    // Join gap-filled assemblies with their BUSCO results
    // BUSCO output from ASSEMBLY_QC_TELOCLIP is per-haplotype
    if (qc_on) ch_final_busco_table = QC_PHASE.out.final_busco_table

    ch_finalized_assembly
        .join(ch_final_busco_table)
        .map { meta, assembly, full_table ->
            tuple(meta.id, assembly, full_table, "final")
        }
        .set { ch_snail_plot_final_input }

    // QC-dependent: it joins ch_final_busco_table, which only exists when QC_PHASE ran.
    // Its output is read by REPORTING, so it needs the same defaulted-channel treatment as
    // the other gated processes: reading a gated process output directly is what produced
    // the "Access to .out is undefined" failure three times in a row here.
    ch_snail_final = Channel.empty()
    if (qc_on) {
        SNAIL_PLOT_FINAL(ch_snail_plot_final_input)
        ch_snail_final = SNAIL_PLOT_FINAL.out.snail
    }
    /*
    ========================================================================================
        COVERAGE BOOK - HiFi coverage visualization for final assemblies
    ========================================================================================
    */

    // Mapping is reusable evidence; rendering remains gated by QC/post-assembly.
    ch_final_hifi_bam = Channel.empty()
    if ((capabilities.hifi || capabilities.ont) && (params.run_final_hifi_mapping || (qc_on && post_on))) {
        FINAL_READ_EVIDENCE(ch_finalized_assembly, READ_PREPARATION.out.long_reads,
            qc_on && post_on, ch_coverage_book_script)
        ch_final_hifi_bam = FINAL_READ_EVIDENCE.out.bam
        ch_versions = ch_versions.mix(FINAL_READ_EVIDENCE.out.versions)
    }
    // =========================================================================
    //  SUMMARY REPORT  (manifest assembly + report -> workflows/reporting.nf)
    // =========================================================================
    // ---- chimera tables for the report ---------------------------------------------
    // Built inside CHIMERA, which owns the channels they come from.
    ch_misassembly_registry_rpt = CHIMERA.out.registry
    REPORT_PAINTINGS(ASSEMBLY_ELIGIBILITY.out.manifest)
    ch_versions = ch_versions.mix(REPORT_PAINTINGS.out.versions)
    // Record software evidence even when QC or the full report is disabled.
    RUN_PROVENANCE(ch_versions)

    // Consumes outputs of both QC_PHASE and FINAL_VIZ, so it needs both.
    ch_detailed_report = Channel.empty()
    if (params.run_report && qc_on && post_on) {
    REPORTING(
        ch_finalized_assembly,
        ch_snail_final,
        ch_final_contact_maps,
        ch_viz_dotplot,
        ch_viz_riparian,
        ch_viz_tidk,
        ch_qc_metrics,
        ch_qc_plots,
        QC_PHASE.out.spectra,
        ch_qc_report_html,
        ORGANELLE.out.annotation,
        ORGANELLE.out.stats,
        ORGANELLE.out.circular_map,
        READ_PREPARATION.out.genome_results,
        READ_PREPARATION.out.genome_size,
        ch_sample_identity,
        ch_input,
        ch_ploidy_by_sample,
        ch_telomere_for_report,
        ch_pairwise_summary,
        ch_teloclip_stats_for_report,
        ch_pangenome_report_for_report,
        ch_name_map_for_report,
        ch_misassembly_registry_rpt,
        RUN_PROVENANCE.out.versions,
        ch_summary_report_script
    )
    ch_detailed_report = REPORTING.out.report
    }
    else {
        log.info "[INFO] detailed assembly report needs QC and post-assembly outputs; main report is independent"
    }
    if (params.run_report) {
        MAIN_REPORTING(ASSEMBLY_ELIGIBILITY.out.manifest,ch_input_status,
            FINALIZE_ASSEMBLY.out.name_map,REPORT_PAINTINGS.out.blocks,ch_qc_metrics,
            CHIMERA.out.decisions,CHIMERA.out.verifications,PANGENOME.out.report.mix(PANGENOME.out.summary,PANGENOME.out.manifest),
            ch_detailed_report,CONTIG_REFINEMENT.out.purge_stats,CONTIG_REFINEMENT.out.organelle_stats,
            ch_viz_dotplot,ch_viz_riparian,ch_final_contact_maps,
            qc_on ? QC_PHASE.out.final_mapping : Channel.empty(),
            ORGANELLE.out.circular_map,ORGANELLE.out.stats,ORGANELLE.out.annotation,ORGANELLE.out.recovery_status,
            ORGANELLE.out.plant_reports,
            ch_qc_plots,ch_teloclip_stats_for_report,ch_qc_report_html,ch_snail_final,
            ch_input.map { meta,reads -> [sample:meta.sample.toString(),hifi:meta.hifi==true,ont:meta.ont==true,ont_qc:meta.ont==true && qc_on && params.run_ont_qc,hic:meta.hic==true,shortread:meta.shortread==true,pmat:meta.mito_tool=='pmat'] }.toList(),
            CHIMERA.out.registry,RUN_PROVENANCE.out.files,PSMC_ANALYSIS.out.report,ch_contamination_reports)
    }
}
/*
========================================================================================
    WORKFLOW COMPLETION
========================================================================================
*/

workflow.onComplete {
    log.info """\
        Pipeline completed!
        Status    : ${workflow.success ? 'SUCCESS' : 'FAILED'}
        Results   : ${params.outdir}
        """
        .stripIndent()
}
