# Pangenome report structure and planned contributions

Agreed design, 2026-12-02. This describes the intended report, not a claim that
every analysis is implemented. It incorporates the current graph-QC/reporting
work and the remaining mapper, Swave/SV and private/accessory evaluations from
the [canonical execution plan](../planning_docs/remaining-pipeline-work-2026-10-15.md).
It supersedes the earlier figure-heavy preview layout as the presentation target.
Existing accepted calculations remain unchanged unless their analysis is
explicitly revisited and validated.

User acceptance, 2026-12-02: this report structure is accepted. Revisit its
presentation after the remaining pangenome components are finished, rather than
continuing layout iterations now. Production-sized publication/acceptance remains
a separate gate. Next implement component/chromosome correspondence, then the
bounded Giraffe/GraphAligner comparison, Swave/SV evaluation and private/accessory
support in the agreed order.

Implementation, 2026-12-02: the overview, compact QC/accounting section, prominent
non-QC PCoA/tree, single main sharing/accumulation views and expandable supporting
material are implemented in the production report renderer. The real-evidence
local preview is `comparisons/graph-qc-report-preview-02/reports/main/pangenome_373251.md`.
Component/chromosome correspondence passed full-size native acceptance on
2026-12-03 and is integrated into enabled pangenome QC, with combined production
publication acceptance pending. The standalone [HiFi mapper pilot](read-mapper-pilot.md)
is built and full-graph native execution/raw-GAF reconciliation passed
[CREST review](../planning_docs/read-mapper-pilot-01-assessment.md).
[Additional selection tests](../planning_docs/read-mapper-selection-01.md) select
Giraffe for routine sampled HiFi QC, with GraphAligner explicitly optional.
The [production read-QC branch](pangenome-read-qc.md) now implements operation-aware
reporting and reference-chromosome footprints from the exact GBZ. Native local
consumer/import/cache tests and [full-size CREST acceptance](../planning_docs/read-qc-integration-01-assessment.md)
pass (19 tasks; all cached on resume). Combined production publication acceptance
remains pending. Update 2026-12-04: optional bounded Swave, private-support
and whole-CLIP Pangrowth consumers are now wired into `main.nf` and this report.
See the [combined integration run](pangenome-integration.md). Native local
multi-focal/collector/cache checks pass; combined CREST acceptance remains open.
The three optional analyses remain default-off and scope-labelled.

Accounting labels explicitly define CLIP traversal as graph-node lengths counted
per path visit. FULL W-coordinate spans are reported as partial available totals
with measured/total source-sequence counts, not as complete assembly coverage.
The source-review caption states its filtered low-retention rule; all checked
source records remain linked. Missing optional/planned results and broken figure
links are separate conditions. The local HTML preview embeds existing plot images
to avoid dependence on a Markdown viewer's relative-path handling; production
publication still requires validation on the actual output tree.

## 1. Overview

Keep the opening compact:

- Species, contributing individuals/haplotypes, haplotype availability, reference,
  graph role/version and identity.
- Graph sequence size and component count.
- Explicit check/analysis status and counts of existing review findings, with
  links to the corresponding rows and evidence.
- A short contents list: QC/input representation and pangenome results.

Use Completed, Review entries present, Disabled, Skipped, Unavailable and Failed
with distinct meanings. A completed calculation is not a biological pass. Pilot
scope must remain explicit. Show optional analysis state compactly rather than
leaving large empty sections. Do not publish broken links to anticipated outputs.

## 2. Graph QC and input representation

| Contribution | Main report | Details / retained evidence | Current state |
| --- | --- | --- | --- |
| Assembly-to-graph accounting and source review | One assembly-level accounting view; existing source-review entries directly below it | Separate input length, FULL/CLIP path traversal length and available source-coordinate alignment coverage; mapping target and denominator explicit | Existing evidence; compact presentation to build |
| Component/chromosome correspondence | Matrix of chromosome-labelled path membership across components, with component sizes; unplaced/composite labels explicit | Path/component membership and chromosome attribution tables; supported exceptions with links | Full-size native acceptance passed; integrated, combined publication gate pending |
| Gretl group comparisons | Labelled actual-unit comparisons within haplotypes and within individuals | Relative heatmap, additional metrics, native values and validation | Native consumer accepted; revised rendering locally checked |
| Intrinsic graph structure | Compact size/connectivity summaries | Degree distribution with readable axis, component/cycle observations, retained FULL/CLIP accounting, composition and available ordering metrics; MultiQC HTML/data | Much implemented/accepted; remaining topology scope and combined production acceptance open |
| Read-to-graph consistency | Operation-aware sampled-query accounting and linked reference-chromosome footprints | Source/sampling fingerprints, native alignments, per-read metrics, explicit skips, shared indexes and resource/reuse records | Default Giraffe branch passed full-size native/import/cache acceptance; GraphAligner optional. Combined production publication acceptance pending |

Component counts alone do not establish component/chromosome correspondence.
Chromosome-labelled paths spanning components and components containing several
chromosome labels are measurements to inspect, not automatic error calls.
Similarly, low retained path length is a source-review screen, not proof of lost
DNA; source-coordinate coverage is a different measurement. Cactus construction
GAF evidence and 1D ordering metrics remain distinct from final-graph read support
and genomic physical distances.

The mapper pilot uses reproducible matched read subsets. Indexing time, mapping
time and memory belong in its detailed benchmark so a method can be selected.
Production need not run both mappers. Reusing compatible mappings for later
analyses is conditional on their graph/sequence scope and sampling being adequate;
a sampled global QC result alone does not establish absence at a private region.
Mapping contributing samples' reads is consistency evidence, not an independent
truth set or new-sample genotyping analysis.

## 3. Pangenome composition, relationships and variation

These are biological/descriptive results, separate from QC.

### Relationships among assemblies

Lead with the existing PCoA and descriptive tree together. State the biological
unit, sequence-sharing distance and coordinate/graph scope in a fixed caption;
do not present the tree as a validated species tree. Keep similarity heatmaps,
distance matrices, ordination coordinates/eigenvalues and tree downloads in
expandable details. Preserve within-individual haplotype identities in labels.

### Sequence sharing and accumulation

- One main sharing composition figure with haplotype/individual panels. Show
  class definitions and the observed cohort denominator once. Put redundant
  carrier histograms and detailed partitions in expandable views.
- One main accumulation figure with the accepted observed-cohort subset band.
  It is not population or fitted-parameter uncertainty. Retain exact values and
  the sampling/enumeration scope. Do not imply fitted-model confidence intervals
  have been implemented.
- Keep the agreed descriptive growth fit and configured open/closed classification
  available: compact per-group summary and expandable fit curves, coefficients,
  diagnostics, cutoff, fitted domain and minimum-size/skip reasons. Avoid making
  the classification the report headline.
- Retain chromosome, haplotype and chromosome-by-haplotype attribution as detailed
  regional views. Preserve global cohort definitions and keep unplaced/composite
  sequence explicit; overlapping chromosome unions are not additive partitions.
- **Optional Pangrowth:** when enabled, add matched-scope canonical k-mer union/core
  comparisons, k values, counting policy and exact tables. Recommend 21-mers for
  the inexpensive comparison, with 31-mers an explicit sensitivity option. Keep
  graph bp and k-mer counts distinct. Standalone pilot accepted; optional
  production integration is implemented and default-off; combined CREST acceptance is pending.

### Structural variation and rearrangements

Expected contribution from the planned Swave method evaluation and graph-SV work:

- A compact summary of supported event classes, size distributions and chromosome
  locations, with the assessed cohort/regions and method visible.
- A presence/genotype summary only where the chosen validated method supplies
  meaningful biological-unit assignments. Missing or unassessed is not reference.
- Detailed event/coordinate tables, selected diagnostic plots and downloadable
  original graph calls plus interpreted event relationships. Preserve nested-event
  parentage; distinguish event count, affected bp and net sequence gain.
- Keep the existing VCF export audit linked as a technical product. Valid exported
  records are not already validated INV/DUP/translocation classifications.
- Optional SyRI results appear as supplementary assembly-pair evidence with their
  chromosome-set restrictions and skips; they do not replace graph-wide analysis.

These are expected output contracts, conditional on known-answer tests and bounded
native evaluation. Do not advertise event classes, a whole-cohort result or read
validation that the selected method has not demonstrated. The [Swave pilot](swave-pilot.md)
now passes [bounded real GREF-region CREST acceptance](../planning_docs/swave-pilot-01-assessment.md)
as well as known-answer/cache tests. Optional production/larger-workload
integration is implemented with explicit bounded manifests; larger-workload and combined CREST acceptance remain pending. Native reference/missing genotypes and breakpoint
precision require explicit limits. Use unique allele-record keys rather than
native IDs for genotype joins, and expose source sites with no emitted split call.

### Private/accessory sequence support

Add this subsection only when the explicitly enabled analysis runs:

- Summarise candidate private-to-haplotype and private-to-individual sequence
  separately, with observed cohort size and analysed scope.
- Show candidate-region evidence versus matched controls, with read/alignment or
  k-mer support and explicit support availability/detection limits.
- Link a region coordinate ledger, extracted sequences and per-region evidence.
  Keep distinct graph bp separate from assembled-copy lengths.
- Preserve repeat/multimapping ambiguity, insufficient coverage and unassessed
  regions. A private graph category alone does not establish biological novelty;
  absent support does not automatically establish absence.

This extends the sharing categories with support evidence; it should not repeat
the whole-cohort composition figures or silently relabel every cloud region
validated private sequence. The replacement [bounded evidence pilot](pangenome-private-evidence.md)
now passes native known-answer tests and the [full-size bounded CTlk pilot](../planning_docs/private-evidence-pilot-01-completion-assessment.md),
including all five full-read databases and all eighteen cached tasks. Subsequent
production/cohort wiring is now implemented with configurable focal manifests;
combined CREST acceptance remains pending. The older automatic-verdict prototype stays uncalled.

## Presentation and implementation rules

- Use fixed, concise captions for measurement definitions, units, denominators and
  limitations. Do not generate project-specific explanatory narratives or speculate
  about the cause of observed differences.
- Show structured findings only from explicit checks. No composite quality score,
  invented biological threshold or automatic assembly-edit recommendation.
- Prefer one main figure per question, expandable secondary views, one evidence
  link per subsection and a compact methods/downloads block instead of duplicate
  figure/link lists. New figures use the pinned R plotting workflow.
- Separate evidence generation and presentation. Reuse accepted data, stable
  graph/sample identities and compatible indexes; keep report changes outside
  expensive-task inputs.
- Independent controls and status reporting apply to each analysis. A disabled
  optional analysis does not fail unrelated graph/QC work.

Progressive-construction experiments, 2D layouts, consumer-specific alternative
VCF/decomposition exports and additional grouping prototypes remain candidates
for later evaluation, not promised main-report panels. If selected and validated,
focused outputs belong in technical/regional details. PSMC remains in the separate
demographic-history report; assembly contamination/QC remains in its own sections.
Gene/repeat annotation and new-sample graph genotyping are outside this work.

## Delivery order

1. Shorten/reorganise existing outputs around this structure, including the existing
   PCoA/tree in the non-QC section; validate local real-evidence previews.
2. Add and validate component/chromosome correspondence and the planned bounded
   mapper comparison; populate their QC outputs from the accepted methods.
3. Per the updated user instruction, complete private/accessory evidence first,
   then the Swave/SV evaluation. Revisit the overall report and make final changes
   after both components are complete.
4. Add optional Pangrowth to ordinary production invocation when implementing its
   accepted optional integration; preserve its independence from default QC.
5. Bundle compatible changes in combined production publication/resume acceptance,
   then complete the planned production-tree cleanup. Do not rerun assemblies or
   accepted expensive graph calculations just to review report presentation.

Related scope: [graph QC and growth](../planning_docs/pangenome-qc-growth-followup.md),
[optional analysis contracts](../planning_docs/post-core-optional-analyses-plan.md),
[current implementation assessment](../planning_docs/graph-qc-report-design-01.md).
