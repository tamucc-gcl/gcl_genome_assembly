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
