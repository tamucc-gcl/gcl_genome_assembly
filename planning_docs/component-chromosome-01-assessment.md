# Component/chromosome native acceptance — 2026-12-03

**PASS**, from `component-chromosome-01.review.tar.gz`, controller 1581099.
Three tasks completed with zero failures/retries. Full-size native consumer
acceptance is complete; combined production invocation/publication remains open.
The returned archive does not include a full-size resume run; native small-graph
three-task cache/resume checks remain the evidence for the consumer cache boundary.

## Independent reconciliation

- Original CLIP SHA-256 matches the accepted OG:
  `e7e623847e563bfd9c6f81c59448e22e553040451391aa8f289cf181c76dc352`.
- All 146,030,697 nodes, 202,693,694 edges and 1,959,912,899 graph bp
  reconcile with the accepted Gretl/native ODGI scope.
- 122,675 original-node ID ranges are mutually disjoint. Their counts match
  each component's nodes and cover the complete original node inventory.
- All 7,749 original path identities agree with accepted Gretl path identities,
  including assembly/individual assignments. Contiguous coordinates account for
  each complete path; 802,150,730 steps and 9,422,481,814 traversed bp reconcile.
- All ten haplotype and five individual traversal totals match accepted Gretl
  measurements exactly.
- Every one of 139 chromosome/composite/unplaced distinct-bp totals matches the
  earlier independently implemented retained carrier-depth consumer. Matrix
  denominators and fractions reconcile with those totals.
- All report links target nonempty files. The actual figure was visually checked;
  plotting versions match the pinned R environment. No graph re-count or raw-GFA
  reinterpretation is claimed from the review archive, which contains derived
  membership and structured evidence rather than the full native GFA exports.

## Observations

Fifteen weak components; no empty paths or original paths spanning components.
All graph nodes are visited by at least one original path. Each component has one
dominant ordinary chromosome label; five components also have smaller additional
ordinary labels:

| Component | Ordinary label amounts (Mb) |
| --- | --- |
| C003 | chr12 76.808; chr13 1.162 |
| C004 | chr13 75.193; chr3 1.052 |
| C008 | chr2 162.590; chr14 0.282 |
| C009 | chr3 162.120; chr13 0.717 |
| C012 | chr6 146.127; chr10 0.429; chr3 0.317 |

These are path-label attribution observations. They do not call errors, biological
rearrangements or a fusion. Composite/unplaced labels remain explicit and can
overlap ordinary labels at the same nodes. No additional biological investigation
is required to accept the functioning consumer.

## Measured resources and integration

| Task | Execution time | Peak RSS |
| --- | ---: | ---: |
| Native export/decomposition | 53m55s | 183.7 GB |
| Membership/matrix aggregation | 9m01s | 7.2 GB |
| R report | 4.6s | 156.2 MB |

Total first-submit to completion was about 69 minutes including scheduling and
environment overhead. The native request is now 256 GB (previously 192 GB),
with two CPUs and the existing 12-hour limit. Summary/report requests remain
24 GB/4 GB. Other cohort sizes/topologies may have different resource use.

The module is wired into the existing enabled pangenome QC branch, independently
of growth/ordination. Reports publish to `pangenome/<taxid>/qc/components/` and
the species report embeds the matrix in QC with a completed descriptive status.
Report-path registration and software-version collection are included. Validate-only
and disabled pangenome runs do not invoke it. No new production run was launched.

Integration checks: four R report cases passed, including old/unavailable component
data and disabled sections. The production report collector fixture passed the new
report path, image URL and status. On resume its five evidence tasks were cached;
the lightweight main renderer reran for new invocation metadata. Native cohort-wide
publication acceptance remains to be combined with subsequent accepted work.

Next: bounded Giraffe/GraphAligner evaluation for graph consistency using matched,
reproducible read subsets. Keep index cost separate from mapping cost and select
the production route from measurements, without treating self-mapping as a truth set.
