# ONT read characterization

Use `ont_read_qc.nf` to plan assembly from basecalled ONT genomic DNA reads.
The workflow does not assemble, filter or polish the ONT input. The main
assembly workflow rejects ONT rows until nuclear assembly support is enabled.

## Run

Use a fresh analysis directory for each input set and keep the work and
Nextflow cache directories for resume. Set `pipeline` to the checkout.

```bash
nextflow -C "$pipeline/ont_qc.config" run "$pipeline/ont_read_qc.nf" \
    -profile slurm -resume -w "$PWD/work" \
    --sample_sheet "$PWD/reads.csv" --outdir "$PWD/results"
python3 "$pipeline/development/ont_qc/check_results.py" \
    --sheet reads.csv --results results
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
for queue, scratch and environment cache as needed. The controller calls
Python 3 for the optional publication check.

## Read the report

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

## Local regression checks

Run `development/ont_qc/test_stats.py` with Python and NumPy. In an empty
test directory run `development/ont_qc/fixture.py` from the checkout to create
synthetic input tables under `inputs/`. Check `mixed.csv`, `ont.csv` and
`paired.csv`. The two negative sheets `bad.csv` and `both.csv` should fail
during validation. Use `--jellyfish_hash_size 2M` for the tiny fixture only.
