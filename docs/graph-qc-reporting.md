# Graph QC and reporting: first extension batch

Implementation status: first native CLIP pilot accepted (controller 1579522,
`graph-qc-reporting-01.review.tar.gz`). ODGI completed in 1h 50m 1s at 104.6 GB
peak RSS; MultiQC completed in 8.7s. Both parser sources, all 21 report links,
reproducible growth fits and ordinary fit/plot cache reuse passed review.
Production integration and the remaining graph-QC scope are not yet accepted.

The second native pilot is also accepted for computation/evidence: controller
1579545, seven successful tasks, no retries. Carrier variability took 8m02s at
5.7 GB; native degree took 30m09s at 92.8 GB. Exact retained subset results and
graph counts reconcile; the known-example `odgi heaps` cross-check passed.
A degree-axis labeling correction was rendered locally from native evidence.
See [the second-pilot assessment](../planning_docs/graph-qc-extensions-02-assessment.md)
for limitations and the remaining production integration gate.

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
variability bands. The next batch below adds explicitly scoped consumers;
it does not reinterpret the first pilot as having measured these already.

## Retained evidence and variability extension — 2026-11-30

Implemented in the normal pangenome workflow; full-size standalone CREST
computation accepted, production integration pending:

- Native `odgi degree -d` on the original CLIP graph, checked against the
  accepted graph SHA-256. Publish the complete compressed node table, histogram,
  node-weighted summary and a separate R figure. No graph mutation or compaction
  is required for this operation.
- Reuse global Panacus and regional coverage tables to summarize biological-unit
  carrier depth. Repeated traversals do not count as extra carriers. Global bins
  include unrepresented graph sequence; chromosome unions contain represented
  sequence and may overlap. The figure shows ordinary chromosome/unplaced scopes;
  all composite scopes remain in the evidence tables. This is not read coverage
  or a copy-number inference.
- Reuse FULL/CLIP node/base accounting and the retained Cactus `graph-stats.tsv`.
  These partition statistics describe CLIP construction before final joined export;
  they are not final chromosome-union topology. FULL topology is explicitly
  unmeasured. No extra full-graph ODGI statistics scan is scheduled.
- Summarize retained construction GAF when available, with identity-aware query
  unions, overlapping span, primary/secondary/unspecified counts, match fraction
  and optional NM edit rate. Missing tags remain unavailable. These alignments
  target the construction graph, not a certified finalized CLIP graph; they are
  assembly evidence, not independent read validation. Missing GAF does not trigger
  remapping or imply zero support.
- Extract compact carrier bitmasks from CLIP paths, deduplicating fragments and
  repeats, and aggregate distinct node lengths by carrier pattern. Individual
  masks union their observed haplotypes. Histograms must agree exactly with
  accepted Panacus counts; expected union curves must agree within 1 bp.
  Evaluate actual subset unions rather than treating bases independently.
  Publish central 95% discrete subset quantiles and conditional SD, separately
  for haplotypes and individuals, plus observed haplotype availability.

The band describes variability **within the observed cohort**, not uncertainty
in fitted parameters or an unsampled population. Full-cohort variability is zero
by construction. The descriptive fit remains unchanged. No extrapolation or
ordinary regression confidence interval is added.

Controls: `pangenome_variability_max_exact=65536` subsets in total;
`pangenome_variability_replicates=1000` uniform subsets with replacement per size
when enumeration is too large; seed `42`; work budget `100000000` carrier-pattern
checks. The ten-haplotype/five-individual cohort is small enough for enumeration.
Unsupported cohorts above 64 haplotypes, or budgets supporting fewer than 100
sampled subsets per size, report not-estimated status. Invalid graph identities
or inconsistent evidence fail rather than silently replacing the measurements.
Extraction has a hard one-million-pattern resource guard. The extra GFA scan is
necessary because a frequency histogram does not retain which samples co-occur.

Local validation: known linked-block variance and hypergeometric means, repeated
walks/fragments, group folding, mismatched evidence rejection, GAF overlap and
missing-tag handling; seven actual Nextflow tasks and seven cached tasks on
resume. Native ODGI 0.9.4 and Python 3.11/numpy 1.26.4 were exercised. Actual R
figures were rendered and inspected locally; pinned Linux R environments and
full-size runtime/memory were subsequently accepted in the second pilot. Retained real project
tables were also rendered without changing their calculations.

After syncing, submit from the CREST project root:

```bash
mkdir -p comparisons/graph-qc-extensions-02
sbatch --parsable --partition=normal --job-name=graph_qc2 \
    --time=1-00:00:00 --nodes=1 --cpus-per-task=1 \
    --output=comparisons/graph-qc-extensions-02/slurm-%j.out \
    gcl_genome_assembly/scripts/comparisons/run_graph_qc_extensions.sh \
    "$PWD/genome_assembly" \
    "$PWD/comparisons/graph-qc-reporting-01/results" \
    373251 "$PWD/comparisons/graph-qc-extensions-02"
```

Seven tasks reuse production evidence and the accepted first-pilot graph identity.
The native degree task initially requests 128 GB/four CPUs/four hours; carrier
extraction requests 24 GB/one CPU/12 hours. These are resource limits, not measured
full-size runtime predictions. No assembly, Cactus, accepted ODGI statistics,
MultiQC or Panacus counting reruns are required. Repeat the same submission for
ordinary pilot cache reuse. Do not run concurrent controllers in that session.

Outputs: `comparisons/graph-qc-extensions-02/results/pangenome/373251/` under
`qc/degree`, `qc/retained` and `sharing/variability`. Return the automatically
created `comparisons/graph-qc-extensions-02.review.tar.gz` plus its
`slurm-<jobid>.out`. The archive omits the large raw node-degree table; that table
remains published on CREST. Production integration/resume acceptance follows
review of this pilot. FULL/per-chromosome topology beyond the retained accounting,
fitted-model uncertainty and independent mapper comparison remain explicit gaps.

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

The user selected [Gretl testing](gretl-pilot.md) before the combined production
integration/resume check, allowing useful QC/presentation additions to be tested
together. The separate graph-QC pilot remains accepted for its measured scope.
