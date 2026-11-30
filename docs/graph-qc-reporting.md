# Graph QC and reporting: first extension batch

Implementation status: local unit tests, real MultiQC parser/report generation,
and R figure checks precede a bounded native acceptance run. This is not full
acceptance of the remaining graph-QC scope.

## Current additions

- A separate `PANGENOME_ODGI_QC` consumer reads the accepted CLIP ODGI graph.
  `odgi stats -m -l -s -g -d` produces the complete native MultiQC YAML, including component
  acyclicity, self-loops, base composition and 1D layout-distance measurements.
  ODGI 0.9.4 does not enable the layout calculations with `-m` alone despite its
  help text, so they are requested explicitly. The input is hashed and never
  changed. If ODGI requires compact node IDs, only a disposable task-local copy
  is optimized with `odgi sort -O`; this does not topologically reorder nodes,
  and compaction is recorded in the ordering provenance. Existing graph construction,
  basic statistics and sharing task scripts are unchanged.
- MultiQC 1.25.1 combines that YAML with existing `bcftools stats` evidence.
  Both parser outputs are mandatory; native ODGI counts must match the parsed
  data. HTML, data directory, raw YAML, graph identity, scope and summary are
  published under `pangenome/<taxid>/qc/`, linked through the main report.
- Separate standard-library calculations fit the validated Panacus union curve
  for haplotypes and individuals: `P(m)=k*m^gamma`, OLS in log space. The fit
  domain, residuals, coefficients, R-squared and configured classification are
  retained under `sharing/model_fit/`. R/ggplot renders the separate fit figure.
  Existing observed Panacus tables and their group definitions are unchanged.
- `pangenome_growth_fit_min_units=5` (hard floor 3) and
  `pangenome_growth_open_cutoff=0.1` control the descriptive fit. Below the
  minimum, or if the user did not request a union curve, retain an explicit
  not-fitted result. Flat curves are valid. No extrapolation or confidence
  intervals are supplied. Haplotype dependence and small individual N remain
  explicit limitations.

Cycles do not automatically fail QC. Layout distances are not genomic distances.
GREF VCF records are not a validated SV classification. This batch does not claim
FULL/per-chromosome intrinsic QC, node-degree distributions, scoped node-depth
summaries, assembly-GAF statistics, read-to-graph mapping, or validated growth
variability bands. These remain on the agreed checklist.

## Bounded native pilot

From the CREST project root after syncing the pipeline:

```bash
mkdir -p comparisons/graph-qc-reporting-01
sbatch --parsable --partition=normal --job-name=graph_qc \
    --time=12:00:00 --nodes=1 --cpus-per-task=1 \
    --output=comparisons/graph-qc-reporting-01/slurm-%j.out \
    gcl_genome_assembly/scripts/comparisons/run_graph_qc_reporting.sh \
    "$PWD/genome_assembly" 373251 "$PWD/comparisons/graph-qc-reporting-01"
```

This uses the production graph and Panacus/VCF tables and submits four analysis/
report tasks. It does not run assembly, Cactus, Panacus counting, read mapping,
or contamination searches. The ODGI task initially requests four CPUs and
128 GB based on prior graph-statistics measurements; measure its actual runtime
and memory rather than assuming a cost for the richer metrics. The other tasks
are small report/fit/render operations. There is one graph scan plus hashing;
the graph is not copied into the pilot archive. Sparse node IDs may require a
temporary optimized copy; the task checks available disk before creating it.

Output: `comparisons/graph-qc-reporting-01/results/pangenome/373251/`.
Return `comparisons/graph-qc-reporting-01.review.tar.gz` and its `slurm-<jobid>.out`.
Repeat the identical submission to test ordinary resume in the isolated pilot
session. Standalone pilot task results are not automatically production cache
entries. The implementations are also wired into normal `main.nf`; production
resume acceptance follows review of this pilot.

The launcher resolves the pipeline from `SLURM_SUBMIT_DIR`, since Slurm executes
a spool copy of submitted scripts. `GCL_PIPELINE_DIR` can override that location.
Git revision/diff are recorded when available; synced copies without `.git` are
supported and retain SHA-256 fingerprints of the runtime files instead.

## Sources and follow-up order

- [Native ODGI statistics options](https://github.com/pangenome/odgi/blob/master/docs/rst/commands/odgi_stats.rst)
- [MultiQC ODGI format and interpretation](https://docs.seqera.io/multiqc/modules/odgi)
- [Panacus](https://github.com/codialab/panacus)
- [Agreed follow-up scope](../planning_docs/pangenome-qc-growth-followup.md)

After this work: Gretl pilot; integration if useful; k-mer Pangrowth comparison;
Giraffe versus GraphAligner; Swave testing; private/accessory evidence. No
additional tool is enabled merely by appearing on that list.
