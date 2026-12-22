# ONT nuclear assembly and read quality

Use the standard `main.nf` workflow with one merged, basecalled simplex
FASTQ.gz per sample. Resolve relative paths from the sample sheet directory.
Supply a taxid or species and leave the HiFi BAM field empty for ONT rows.

```csv
sample_id,taxid,ploidy,ont_fastq,sr_r1,sr_r2
sample_A,12345,2,reads/A.fastq.gz,reads/A_1.fastq.gz,reads/A_2.fastq.gz
sample_B,12345,2,reads/B.fastq.gz,,
```

```bash
nextflow run main.nf -profile slurm -resume --sample_sheet /project/data/samples.csv \
    --qc_mode all_stages --run_post_assembly true --run_pairwise_alignments false \
    --outdir /project/comparisons/ont-assembly/results
```

Nuclear assembly runs once per sample. It uses hifiasm 0.25.0 with `--ont`,
the allocated threads and an output prefix. Without Hi-C, the default
`n_hap=1` adds `--primary` and retains the primary graph and FASTA.
Set `n_hap=2` for two partially phased outputs without Hi-C.
Diploid Hi-C rows default to two outputs and use the existing Hi-C
interface. ONT with Hi-C still needs validation on real paired data.

The HiFi tuning settings do not apply to ONT. The optional non-negative
integers `--hifiasm_ont_rl_cut` and `--hifiasm_ont_sc_cut` pass through
as `--rl-cut` and `--sc-cut`. Omit both to use native defaults. The input
FASTQ goes directly to hifiasm. QC thresholds never select assembly reads.

- Assembly files are under `assembly/contig/hifiasm/` and `assembly/final/`.
  FCS retains the usual pipeline settings. ONT bypasses Inspector, gap filling,
  telomere extension and polishing.
- Depth uses ONT reads with minimap2 `map-ont`. Matched paired shotgun reads
  feed GenomeScope and Merqury. Without a pair those two measurements are
  unavailable. A size supplied for the read report only affects nominal depth.
- With QC enabled the ONT overview is `qc/ont/read_qc.md`. Set
  `--run_ont_qc false` to skip the raw-read scan and its reports.
- Chimera detection is off for runs containing ONT. Use a separate supported
  run for reviewed cuts, PSMC or pangenome work. See [future work](future-work.md).

## Optional haplotig purging

External `purge_dups` is off by default. Hifiasm's own purging settings are
independent. Set `dedup=purge_dups` in a sample row to opt in, or use
`--run_purge_dups true` for long-read rows with no explicit strategy.
A row with `dedup=none` takes precedence. The global `--dedup` setting, if
specified, takes precedence over the boolean switch for rows with a blank
`dedup` field. Short-read assemblies do not support `purge_dups`.

Each selected primary assembly or haplotype is processed separately after
organelle filtering and before FCS. The pipeline maps the original ONT reads
with minimap2 `map-ont` or HiFi reads with `map-hifi`. It estimates depth
cutoffs with pbcstat and calcuts, combines depth with assembly self-alignment,
and runs `get_seqs -e` on candidate intervals. With no candidates the input
FASTA passes through unchanged. Changing the ONT purge option alone allows
Nextflow to reuse the original hifiasm run with `-resume`.

Use `--qc_mode all_stages` for a comparison. Check the organelle-filtered
stage (or initial assembly if filtering was bypassed) against `ctg.purged`.
Check retained span, single-copy and duplicated BUSCOs, k-mer completeness
and QV together. A decrease in duplicated BUSCOs can also reflect loss of
real gene copies. Check the depth histogram and automatic cutoffs before
accepting a purged assembly.

- `assembly/contig/purge_dups/` contains each assembly's depth histogram
  (`.PB.stat`), cutoffs, candidate BED, purged and haplotig FASTAs, log and
  `.purge_summary.tsv`. The BED and haplotig FASTA may be empty. Sequence
  counts and net bp removed come from the actual FASTAs.
- `qc/assembly/merqury/<stage>/<sample>/spectra/` contains copy-number
  histograms and plots when k-mer QC is available.
- `assembly/contig/organelle_filtered/*.organelle_filter_stats.tsv` reports
  both the largest qualifying single alignment and the union of reported
  query intervals passing the identity threshold. Unaligned bases may include
  repeats or sequence crossing a reference boundary. Only a single hit
  meeting both thresholds triggers whole-contig removal.

## Plant organelles

ONT rows default to `mito_tool=none`. For a plant, set `mito_tool=pmat`
and supply a versioned `plastid_accession` for an annotated relative. The
pipeline checks the taxon, retrieves the reference from NCBI and downloads
PMAT2, PGA2 and PMGA. PMGA requires Singularity or Apptainer on the worker.
Supply matched shotgun reads for a GenomeScope estimate, or specify
`pmat_genome_bp` in whole bases. This size controls PMAT2 sampling only.

The nuclear hifiasm task receives the full ONT file. For PMAT2 samples it also
uses `--write-ec` and retains the complete corrected FASTQ as `native.ec.fq.gz`
in its Nextflow work directory. This file is excluded from published results.
Allow scratch space for both uncompressed and compressed copies during export.
Keep the work directory and Nextflow cache for reuse with `-resume`.

The pipeline selects 10% of raw read groups by default and retrieves the
matching corrected sequences by read ID. PMAT2 samples up to approximately
twice the haploid genome size from this pool. A separate 1% of raw read
groups is used for junction checks. These reads participated in error
correction but are excluded from PMAT2 input. Reads are grouped by parent
ID when available, otherwise by read ID. To change the two fractions use
`--pmat_correction_per_10000` and `--pmat_validation_per_10000` (defaults
1000 and 100). Both must be positive integers with a sum of at most 10,000.
These settings affect selection after correction only.
Changing the PMAT2 fraction keeps the junction reads fixed.
See `evidence/sampling.json` for raw counts and `evidence/export.json` for
the full export, matched reads and selected IDs absent from the export.

PMAT2's exported sequence and its signed path can disagree on segment
orientation. For each organelle the workflow tests both conventions on a single
closed PMAT2 path with zero-overlap links. Every junction, including closure,
must have spanning reads exclusively supporting the same orientation. Checks
extend across repeated segments to 500 bp of single-copy sequence on either
side. Support for a path does not establish a unique molecular structure.
Only supported paths enter nuclear contig filtering and annotation. Inspect
`assembly/contig/organelle_filtered/` for potential nuclear transfers.
Unresolved paths retain their evidence and appear in the report. Download
and execution errors halt the workflow.

PGA2 annotates the plastome and PMGA annotates the mitogenome. See
`organelle/<sample>/report.md` for the junction evidence, annotations,
circular maps and coding features to review. The checks use the final
GenBank features and preserve the original tool diagnostics separately.
In `assembly_report.md`, **Assembly plots** displays clickable maps for
resolved organelles alongside available snail plots. **Organelle results**
links to the FASTA, GenBank, GFF3, map and QC report for each resolved
organelle. For an unresolved path, follow **Review** to inspect its evidence.

The Illumina comparison is off by default for ONT. With a matched shotgun
pair, `--pmat_compare_illumina true` compares GetOrganelle graphs with
supported PMAT2 sequences. Under `organelle/<sample>/`, look in
`evidence/illumina/` for GetOrganelle outputs and in `evidence/comparison/`
for `alignment.tsv`, unaligned intervals and sequence differences.
The comparison never supplies filtering sequences or edits.

## Standalone read characterization

Use `ont_read_qc.nf` to inspect reads before assembly. This separate workflow
does not assemble, filter or polish the ONT input.

### Run

Use a fresh analysis directory for each input set and keep the work and
Nextflow cache directories for resume. Set `pipeline` to the checkout.

```bash
nextflow -C "$pipeline/ont_qc.config" run "$pipeline/ont_read_qc.nf" \
    -profile slurm -resume -w "$PWD/work" \
    --sample_sheet "$PWD/reads.csv" --outdir "$PWD/results"
```

The sample CSV uses the normal relative-path and sample naming rules.
Supply one merged gzip FASTQ per individual. Paired shotgun reads must be
from the same individual. A single sheet can contain both kinds of rows.

```csv
sample_id,ploidy,ont_fastq,sr_r1,sr_r2,haploid_genome_size
individual_A,2,reads/A.fastq.gz,reads/A_1.fastq.gz,reads/A_2.fastq.gz,auto
individual_B,2,reads/B.fq.gz,,,auto
```

HiFi combined with ONT, missing mates and duplicate file assignments are
invalid. Hi-C metadata can be validated but contributes no reads to QC.
The Slurm profile uses Nextflow 23.10.1 and Conda. Adapt the site settings
for queue, scratch and environment cache as needed.

### Read the report

- Open `qc/ont/read_qc.md` for the cohort and `qc/ont/<sample>/report/read_qc.html`
  for a self-contained individual summary. The adjacent Markdown report links
  the detailed reports and tables. All paths here are relative to the output directory.
- The full scan validates unwrapped four-line FASTQ and counts run, sample,
  flow-cell and basecaller combinations from the headers. Missing attributes
  are reported as unknown. Verify unexpected labels with the sequencing facility.
- N50 is the read length at which descending cumulative yield first reaches
  half of all bases. For each read, take the arithmetic mean of the base
  error probabilities from Phred+33 qualities and convert back to Phred.
  The summary reports the mean and median of those read scores. These are
  predicted qualities, not measured identities against a reference.
- `thresholds.tsv` contains counts, bases, retention and nominal coverage
  for 80 combinations of inclusive length and quality cutoffs. All cells
  are hypothetical. The full yield includes off-target and organelle DNA.
  There is no automatic selection of an assembly cutoff.
- R and ggplot2 render the full-read figures as PNG and vector PDF. The
  HTML embeds both PNGs. Use `plot_bins.tsv`, `summary.tsv` and
  `thresholds.tsv` to regenerate the figures with
  `Rscript --vanilla r_scripts/ont_read_qc.R path/to/report`.
  Plotting package versions are in `plot_versions.tsv`.
- `--ont_qc_sample_size` defaults to 10,000 reads for the separate interactive
  ggplotly view (`sample.html`). A uniform reservoir uses `--ont_qc_seed`
  (default 1729). Set size to zero to skip the interactive view. Only the
  selected lengths and quality scores are exported to `sample_metrics.tsv`.
  The sample FASTQ and full per-read metrics stay in the work directory.
  Treat the work directory as sequence-bearing data.
- With paired data, raw and trimmed FastQC/MultiQC reports accompany
  fastp results. A separate task counts canonical k-mers on the trimmed
  pair with Jellyfish (default k = 21). GenomeScope fits the histogram
  with organism ploidy. Inspect the fit, peaks and reported size range
  before using it to choose coverage. No model fit is a review condition.
  The histogram stays available if the fit needs to be revisited.
- An explicit positive haploid size in bp or with a k/m/g suffix takes
  precedence. Otherwise the grid uses the upper GenomeScope haploid
  length and the table includes both depth bounds. Without either size
  the grid shows yield percentages and depth is unavailable.

## Reading assembly QC

A primary assembly is shown on its own. The interactive report only offers
haplotypes and stages with results. For assemblies without chromosome
assignments, the main report shows the longest sequences, the remaining
span and a cumulative length plot covering every sequence.

When any final sequences have zero mean mapped read depth, see
`reports/main/zero_depth.tsv` for their final and original names and lengths.
Check these against the final FCS evidence before deciding on any action.
Internal adaptor intervals are listed separately in the contig contamination
report. An unassigned GX division provides no evidence for another division.

GenomeScope percentages refer to the multiplicity range beside each value.
They measure separate fits over different ranges, not a confidence interval.
Matched shotgun reads supply the k-mers. ONT reads supply mapped depth.

With QC and post-assembly both enabled, the pipeline publishes final
alignments in `bam/ont/final/`. To retain the BAMs and indexes when either
stage is off, use `--run_final_hifi_mapping true`. The same switch controls
both long-read platforms.

With reporting, post-assembly and QC enabled, open `assembly_details.md`.
The Merqury table links each available copy-number histogram and its line,
filled and stacked plots. `--qc_mode final_only` includes final spectra.
Use `--qc_mode all_stages` to compare earlier stages. A diploid read set can
contain alleles absent from a primary assembly. Interpret low completeness
alongside QV, BUSCO and the spectrum before considering additional purging.

Telomere detection uses the first and last tidk windows on each final sequence.
The defaults are 10,000 bp windows and at least 10 repeats across both strands
(`--tidk_search_window` and `--telomere_min_repeats`). A positive single
window cannot identify which end contains the repeats. These records count
once toward the percentage with repeat evidence and appear as unresolved.
Only distinct positive end windows count as both. A negative single window
counts as none. Sequence lengths come from the final FASTA index.
The tables are `telomeres/all_telomere_summaries.tsv` and
`telomeres/all_telomeres.tsv`. Inspect the window counts under
`telomeres/search/` when a short terminal window affects interpretation.
End-window evidence alone cannot establish chromosome completeness.

For a full assembly run, check published links after Nextflow finishes.

```bash
python3 "$pipeline/py_scripts/validate_report.py" --root /project/comparisons/ont-assembly/results
```
