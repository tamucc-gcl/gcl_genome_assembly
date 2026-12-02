# Graph QC report design revision — 2026-12-01

The [expanded report plan](../docs/pangenome-report-plan.md), agreed 2026-12-02,
is the current presentation target. It incorporates the remaining pangenome
analyses, prefers tree/PCoA in the non-QC section, reduces repetition and uses
fixed measurement definitions rather than generated project-specific narratives.
The implementation and validation described below concern the preceding preview.

## Compact layout implemented — 2026-12-02

The updated preview is
`comparisons/graph-qc-report-preview-02/reports/main/pangenome_373251.md`.
It follows the expanded plan: overview and explicit analysis states; input/CLIP
accounting and five source-review entries; actual-unit Gretl comparisons; and a
non-QC section headed by tree/PCoA, sharing composition and observed-cohort
accumulation. Four figures are visible by default. Heatmaps, topology, other
growth views, regional attribution and remaining technical downloads are collapsed.
Captions define measurements without generated project-specific interpretations.

The main reporter now consumes current-run QC summary/provenance tables and the
complete source-audit table. Existing review selection remains unchanged. Old
filtered source subsets cannot masquerade as whole-assembly accounting: the row
count must match the source audit's input inventory. GAF/PAF covered bp retain
their assessed-source denominators; unknown measurements are not zeros. FULL
coordinate spans remain distinct from graph-path traversal.

Validation: all 13 main-renderer cases passed, including complete/legacy graph
data, disabled sections and reviewed decisions. The actual multispecies Nextflow
workflow passed six tasks, exercising the production collector, all-source rows,
QC metadata and generated accounting table. On resume all five evidence tasks
were cached; the lightweight main report reran for the new run name/start time.
The accepted measurements did not change. The real ten-assembly accounting totals
and partial-coverage denominators were independently reconciled; all 32 preview
links/anchors resolve. Tree/PCoA placement and the four main images were checked.
Production-sized publication acceptance remains pending and can be combined with
subsequent accepted component/mapper work.

Implemented for local review; combined production publication/resume acceptance
remains pending. This revision changes presentation, not biological filtering,
graph construction, native alignments, group identities or QC thresholds.

## Changes

- The species pangenome hub explains how to assess source representation,
  topology, group differences and sequence sharing. Existing source-review counts
  remain explicit. Missing reports are labelled unavailable; absent independent
  read-to-graph validation is not treated as a passing result.
- Existing Gretl, ODGI degree, retained carrier-depth, Panacus sharing and
  observed-cohort variability figures are embedded when explicitly linked by
  their current-run Markdown reports. Older cached reports can be displayed
  without assuming newly introduced figure filenames exist.
- Gretl now leads with labelled actual-unit comparisons: distinct graph Mb,
  repeated traversal percentage and reverse-oriented traversal percentage.
  Panel scales differ and are labelled. Individual shared homologous sequence
  contributes to repeated traversal; orientation alone does not call inversions.
- The heatmap no longer uses nearly saturated group-maximum colours. Each metric
  is centred and divided by its sample SD within its biological grouping; every
  cell prints the original magnitude. Constant columns are neutral. This highlights
  relative differences, including tiny ones, without assigning quality scores.
  Rows retain audited identity order rather than interpreting a clustering as
  biological relatedness. The earlier regional clustered output remains available
  as pilot evidence; it is not substituted for a whole-graph biological analysis.
- A separate report consumer stages with the unchanged evidence helper. The
  original native helper and legacy max-scaled values remain byte-identical.
  Plot dependencies remain pinned R 4.3.3, ggplot2 3.5.2 and readr 2.1.5.

## Validation and preview

Local preview: `comparisons/graph-qc-report-preview-01/reports/main/pangenome_373251.md`.
It explicitly combines accepted cached evidence bundles; it is not a new
production run. All 39 hub links resolve. Returned native Gretl paths, displayed
native values and validation tables remain byte-identical. The two new PNGs were
rendered with the pinned R environment and visually inspected.

- Four native Gretl known-answer tests passed.
- The actual four-task Nextflow workflow and its four cached tasks passed; the
  test reconciles displayed native values and within-group SD calculations,
  including neutral constant columns, and checks all new report targets.
- Five launcher checks passed, including Slurm copied-script handling.
- Main R renderer checks passed for graph QC, reviewed assembly and disabled
  sections. They check linked figures, missing-evidence wording, readable report
  labels and the observed-cohort band's interpretation.

Review this design locally before a combined production report/cache acceptance.
Pangrowth remains optional, default-off by decision; it is not silently added to
the default graph QC report by this revision. Independent graph consistency with
reads remains the separate planned mapper comparison.
