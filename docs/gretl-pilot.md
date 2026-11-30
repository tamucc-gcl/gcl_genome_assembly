# Gretl pilot before combined production integration

Decision, 2026-11-30: assess Gretl before the next production integration/resume
gate, so useful additions can be integrated together. Better presentation of
existing QC is a valid benefit even when a metric overlaps ODGI or Panacus.
The pilot does not enable Gretl in the supported production workflow.

## Scope and reproducibility

Use the accepted production CLIP OG, checking its SHA-256 against the first
accepted graph-QC pilot. ODGI extract 0.9.4 requires compact input IDs; its `-O`
option only compacts the output. Create a disposable `odgi sort -O` copy first,
preserving relative node order and recording that preparation. Check available
task disk against twice the original OG size using symlink-following file size
(`stat -L`); the 120 GB production OG therefore requires about 240 GB free.
The large temporary copy stays in task scratch and is not published. Native ODGI 0.9.4 extracts reference chromosome 1
(or the first numerically named audited reference chromosome) at 1–2 Mb,
with native context-step setting 1, path-fragment merging disabled (`-d 0`),
and disposable ID compaction (`-O`). Export this regional graph using native
`odgi view -g`. The original graph is unchanged. Extraction boundaries alter
degrees and fragment paths; these are regional observations, not whole-graph QC
or complete alternate-allele recovery. A one-million-node guard prevents the
extracted graph from silently becoming an unbounded Gretl workload.

Two copies change only path names, using audited assembly IDs for haplotype
groups and individual IDs for individual groups. This correctly joins the special
reference haplotype with its individual's other haplotype. Preserve the complete
identity rewrite table. No grouping is guessed from specimen naming conventions.
Missing groups in the extracted region are not whole-genome absence calls.

Pin the published Bioconda binary `gretl=0.1.1=hc1c3326_2` (Linux x86-64).
Source release v0.1.1 is commit `57e65118fed176e0438f0e9facee7f8cef393634`.
Record binary SHA-256, reported version, exact commands and runtimes. The pilot
uses explicit PanSN groups, not the released `--haplo` flag. Four native stats
invocations retain both graph and grouped tables for both biological groupings.

## What the pilot evaluates

- Correct graph node/edge/path/base counts, compared with the extracted GFA and
  retained native ODGI YAML. Grouped traversed length, distinct-node length,
  node counts and distinct/traversed fractions must reconcile independently.
- Whether Gretl's additional grouped traversal, reuse, degree and orientation
  fields add interpretable information beyond existing summaries. Repeated
  graph traversal is not automatically an assembly error; within-group distinct
  sequence is not private/accessory sequence.
- Whether a more coherent report/figure presentation helps users interpret QC
  already available. Existing evidence could instead be rendered more clearly
  without adding a production dependency; compare that cost as well.
- Native runtime/memory and retained evidence, separating extraction overhead
  from Gretl itself. Small-region resource use is not a whole-graph guarantee.

Known-answer tests of the released binary found:

1. `--haplo` still returned individual-level groups (source flag ID case mismatch).
   Explicit first-field PanSN grouping avoids relying on that flag; this mapping
   is recorded rather than patching vendor code.
2. Graph-wide mean degree includes index zero in its denominator. On a compact
   24-node/24-edge fixture it reports 1.92 rather than 2. Raw values and validation
   discrepancies are retained; this column is excluded from promoted figures.
3. Both `Depth average` and `Depth average (normalized)` contain the normalized
   value. These fields are not promoted. Graph-level similarity/depth summaries
   exclude zero values and use different weighting from bp-weighted Panacus
   summaries; they must not be compared as the same measurement.

No vendor fixes or replacement biological calculations are included. The R figure
uses only native fields that pass the explicit GFA reconciliation. Full raw tables
remain available for evaluating other metrics and presentation. The first figure
shows traversed sequence and distinct/traversed sequence by biological grouping.

Local acceptance: three known-answer tests with the real pinned Gretl binary;
the actual Nextflow fixture uses sparse source IDs and exercises disposable input
compaction, four tasks, four cached tasks on resume, report links and real
R rendering inspected. The local R render used installed Windows R; the pinned
Linux R environment still requires native CREST acceptance for this pilot.

## Run on CREST

After syncing the updated pipeline, from the project root:

```bash
mkdir -p comparisons/gretl-pilot-01
sbatch --parsable --partition=normal --job-name=gretl_pilot \
    --time=12:00:00 --nodes=1 --cpus-per-task=1 \
    --output=comparisons/gretl-pilot-01/slurm-%j.out \
    gcl_genome_assembly/scripts/comparisons/run_gretl_pilot.sh \
    "$PWD/genome_assembly" \
    "$PWD/comparisons/graph-qc-reporting-01/results" \
    373251 "$PWD/comparisons/gretl-pilot-01"
```

Four tasks: one extraction/preparation task (four CPUs, 128 GB, four-hour limit),
two independent grouped Gretl tasks (four CPUs, 16 GB, two-hour limit each), and
one report/R task. The large original OG must still be hashed and loaded for
extraction and create the temporary compacted copy; a small regional analysis
does not eliminate that overhead. These
limits are provisional, not promised runtimes. No assemblies, Cactus construction
or existing global QC calculations are rerun.

Outputs: `comparisons/gretl-pilot-01/results/report/pilot_report.md`, linked PNG/PDF,
`results/raw/` and `results/prepared/`. Return the automatically generated
`comparisons/gretl-pilot-01.review.tar.gz` and `slurm-<jobid>.out`. The archive
omits the regional GFA copies; they remain published on CREST. Repeating the same
submission uses the isolated pilot's normal `-resume` cache.

Review the report, metric discrepancies and cost before choosing full-graph
evaluation or production integration. Then combine accepted Gretl functionality
with the ODGI/Panacus production report/cache acceptance. Do not claim that a
successful regional pilot establishes full-graph scalability or universal QC
thresholds.

Primary references: [Gretl paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11729725/),
[published release source](https://github.com/MoinSebi/gretl/tree/v0.1.1),
[Bioconda recipe](https://github.com/bioconda/bioconda-recipes/blob/master/recipes/gretl/meta.yaml).
