# Plant organelle comparison

Run the standalone `organelle_pilot.nf` with the pipeline's Nextflow config,
an isolated work directory and a separate output directory. Inputs are one
standard plant row with ONT and matched paired shotgun reads, plus
`--org_genome_bp` giving the estimated haploid span. No nuclear FASTA is
required or modified. Run once per individual regardless of haplotype count.

## Methods

- GetOrganelle 1.7.7.1 takes the pipeline's fastp output. Its reads run
  uses the plant defaults for each target. Keep alternative paths and
  graphs before any graph pruning. The database lives in the test output.
- The pilot partitions raw ONT reads by a deterministic hash of parent
  read ID, falling back to read ID. The default training and evaluation
  fractions are 10% and 1% of IDs (`--org_train` and `--org_holdout` in
  ten-thousandths). Actual base counts are in `sampling.json`. The training
  fraction assumes high coverage and is specific to this experiment.
- Canu corrects the training partition locally within its Slurm allocation.
  [PMAT2 2.2.0](https://github.com/aiPGAB/PMAT2/tree/v2.2.0) takes corrected
  reads with correction disabled in PMAT. The sampling fraction is the
  smaller of 1 and twice the haploid span divided by corrected yield.
  It targets approximately 2× nuclear span, which does not predict
  organelle depth. This is a runtime choice for the experiment.
  The plant mt mode attempts plastid recovery first. See
  [autoMito.c](https://github.com/aiPGAB/PMAT2/blob/v2.2.0/autoMito.c).
- Reported files are candidate paths, including partial and scaffolded
  results. Inspect the native graph and logs for the reason when no path
  was recovered. GFA links with unavailable sequence, complex overlaps,
  mismatched overlap bases or insufficient flanks are left untested.
  The 250 bp anchors, mapping quality and gap filters are exploratory.
  A supported link is local evidence. Reads may be compatible with
  multiple paths, and identical graph boundaries may map ambiguously.

## Review

Start with `organelle/review/report.md`. Compare `paths.tsv`, `links.tsv`
and `agreement.tsv` with the original graphs. Check mitochondrial and
plastid outcomes separately. Both the assembler and the sequencing
technology change between methods. There is no automatic path choice,
annotation, nuclear insertion screen or contig filtering.

## Follow-up comparisons

Run `organelle_followup.nf` with the standard pipeline config and a
different comparison directory per entry point. Use the original
GetOrganelle output directory containing both `go_embplant_*` directories
and `sampling.json` for `--org_source`. Keep the first pilot's work files.

- `-entry BRIDGES` takes the reserved ONT FASTQ as `--org_reads`. It
  aligns reads to the two selected graphs together. Candidate membership
  is checked against graph sequence and orientation, allowing rotation for
  circular paths. The same strand-reversed walk counts only once. Consult
  `support/report.md`, the summary of alternative local traversals, and
  `support/resolution.tsv` for the longer contexts. A row in
  `support/candidates.tsv` links a file to the routes it contains. A blank
  set of observed routes means no qualifying read for those alternatives.
  The GAF and read-level assignments remain in the task work directory.
- `-entry REUSE_EC` takes an ONT training partition as `--org_reads`,
  the reserved FASTQ as `--org_validation` and the estimated nuclear haploid
  length in bp as `--org_genome_bp`. The test runs hifiasm on this subset
  because the original nuclear jobs did not retain corrected reads. It
  exports FASTQ, converts the bases to compressed FASTA, and runs PMAT2
  without Canu. See `comparison/report.md` and `export.json`. Neither the
  corrected sequences nor the nuclear graphs from this test are published.
  A production implementation could instead export corrected reads during
  nuclear assembly. Reassess independence of validation reads in that case.

### Tool selection and limitations

[GraphAligner](https://doi.org/10.1186/s13059-020-02157-2) handles long
reads and de Bruijn graphs. The pilot summarizes GAF paths using project
code. It counts reads with observed flanks on both sides of a repeat,
following the reasoning in [Kozik et al.](https://doi.org/10.1371/journal.pgen.1008373)
and [Wang and Lanfear](https://academic.oup.com/gbe/article/11/12/3372/5637229).
The thresholds described in the generated report are exploratory.
## Full ONT support for GetOrganelle paths

Use `bridges_full.nf` in a fresh comparison directory with the pipeline
configuration. Supply `--org_source` pointing to the original output with
`go_embplant_pt`, `go_embplant_mt` and `sampling.json`, and `--org_reads`
pointing to the original, complete ONT FASTQ.gz. Set `--outdir` and
`-w` inside the new comparison. Run from the same directory with
`-resume` to reuse the alignment during report changes.

This comparison uses every ONT read, including reads used for the corrected
read experiment. Use the original reserved subset for independent checks
against PMAT2. The full run checks read and base totals against the original
partition totals. Those checks cannot establish file identity.

The report in `support/report.md` links three ggplot2 figures (PNG and PDF)
and their source tables. A link requires one alignment spanning the overlap
plus both flanks. A three-segment route requires the same alignment to span
the entire central segment and both flanks. A repeat can have evidence for
multiple configurations. Each configuration is a distinct set of variable
three-segment routes used together at that repeat in a candidate file.
File groups are defined by their complete set of variable triplets. Groups
can differ in longer-range connectivity internally.

The flank check looks through adjacent segments if the immediate context
is short. Both sides must allow 250 bp of context with a qualifying 31-mer.
An assessable route can still be too long for the observed reads. A zero
count alone cannot exclude a route. The 1, 2 and 5 read thresholds describe
sensitivity only. None of these steps changes any candidate sequence.
The compressed GAF and per-read route memberships stay in the work directory.

Run `python3 development/ont_qc/test_organelle_bridges.py` to check
circular boundaries, orientation, duplicate reads, gap and mapping quality
filters, direct link counts, flank context, input totals and neutral handling
of unassessable routes.

[Traversome](https://github.com/JianjunJin/Traversome) is a candidate for
subsequent relative-frequency inference. This pilot asks which traversals
are supported, without fitting genome frequencies or assuming a single
circular molecule. [Oatk](https://github.com/c-zhou/oatk) can also process
assembly graphs and uses segment and arc coverage for path inference.
We retain the GetOrganelle alternatives and test what the reserved reads
add. The corrected-read comparison uses [hifiasm 0.25.0](https://github.com/chhylp123/hifiasm/tree/0.25.0)
and [PMAT2 2.2.0](https://github.com/aiPGAB/PMAT2/tree/v2.2.0).

A separate organelle graph alone does not test whether similar sequence is
present in the nucleus. No result here authorizes removing nuclear sequence.
