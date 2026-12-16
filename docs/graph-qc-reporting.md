# Graph QC and growth

Open `reports/main/pangenome_<taxid>.md` for the species overview and follow
the evidence links for details. Compare [component correspondence](component-chromosome-qc.md)
and [read agreement](pangenome-read-qc.md) alongside the source representation
table. A graph path can revisit sequence. Traversal length alone cannot measure
sequence lost during clipping. Cycles can occur in valid graphs and ODGI layout
distances have no direct genomic interpretation.

## Graph and variant summaries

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

## Graph structure and observed cohort variability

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

## Additional comparisons

Gretl summarizes path sharing. Interpret similarities alongside the source
lengths and available haplotypes. Optional Pangrowth measures canonical k-mer
sets across biological CLIP sequences. Repeated sequence and the chosen k
affect those counts. Compare trends separately from Panacus base-pair totals.
See [optional analyses](pangenome-integration.md#optional-analyses).

## Sources

- [Native ODGI statistics options](https://github.com/pangenome/odgi/blob/master/docs/rst/commands/odgi_stats.rst)
- [MultiQC ODGI format and interpretation](https://docs.seqera.io/multiqc/modules/odgi)
- [Panacus](https://github.com/codialab/panacus)
