# Full-CLIP Gretl QC acceptance — 2026-12-01

Native full-size consumer acceptance: **PASS**, from
`gretl-full-qc-01.review.tar.gz`, controller 1580359. Four tasks completed with
zero failures, retries or ignored errors. Gretl remains default-on, supplementing
ODGI and Panacus as requested. Combined production main-report collection and
production resume acceptance remain outstanding; this run used the actual
production module through an isolated comparison entry point.

## Scope, identity and evidence

- Whole CLIP, no window selection or extraction. Source OG SHA-256 matches the
  previously accepted graph:
  `e7e623847e563bfd9c6f81c59448e22e553040451391aa8f289cf181c76dc352`.
- 146,030,697 nodes, 202,693,694 edges, 1,959,912,899 graph bp and 7,749 paths
  agree with accepted native ODGI measurements and both Gretl graph tables.
- All 7,749 path identity rewrites reconcile with the audited ledger. Ten
  haplotypes and five individuals are represented, including the correctly
  grouped special reference haplotype.
- Independently reconstructed distinct bp for all 15 groups from the accepted
  carrier-pattern tables in graph-qc-extensions-02. These agree exactly with
  Gretl's distinct-node sequence totals and the retained GFA-derived expectations.
- Summed traversal totals agree with the accepted native ODGI step and path-bp
  totals: 802,150,730 steps and 9,422,481,814 traversed bp. Individual traversal
  counts, bp and reverse-oriented bp equal sums of their included haplotypes.
- All 75 heatmap values and their native-fraction/group-maximum scaling reconcile
  with raw Gretl tables. All 12 report links resolve in the archive.
- The known mean-degree denominator discrepancy is correctly retained raw and
  excluded from the heatmap: 2.7760422538 versus 2.7760422728. It is not a
  biological difference. No unsupported metric was silently substituted.
- All five retained runtime-source fingerprints match reviewed code after line
  ending normalization. Native versions match the pinned environments: ODGI
  0.9.4, numpy 1.26.4, Gretl 0.1.1, R 4.3.3, ggplot2 3.5.2 and readr 2.1.5.
  The Gretl executable hash matches the regional pilot. Large normalized GFA
  views stay in Nextflow work/cache and were not independently reparsed locally.

The PNG/PDF heatmap output is readable with the full cohort's names and both
groupings. Fractions keep their actual 0–1 scale; count/length columns scale to
their grouping maximum. The figure is descriptive, not a combined QC score or
phylogeny. Reverse orientation does not establish an inversion; lower individual
distinct/traversed ratios include ordinary sharing between homologous haplotypes.

## Measured resources

| Step | Native realtime | Peak RSS |
| --- | --- | --- |
| Hash/compact/export/group preparation | 38m05s | 104.5 GB |
| Gretl haplotype graph + group statistics | 4m50s | 32.9 GB |
| Gretl individual graph + group statistics | 5m35s | 38.4 GB |
| Validation and R report | 7.8s | 157.2 MB |

Tasks spanned about 46 minutes including scheduler overhead. Preparation dominates
elapsed cost; the two Gretl tasks ran concurrently. This is a measured whole-graph
result, superseding predictions based on the regional pilot.

The initial Gretl task request was 192 GB. Reduce the standard request to 64 GB,
with 128 GB on retry under the existing pipeline retry policy. Keep preparation
at 128 GB based on its observed 104.5 GB peak. This changes resource requests only;
native calculations, inputs, grouping and rendered evidence are unchanged. Larger
graphs/cohorts can require project-specific resource overrides.

## Remaining gate

No additional standalone Gretl run is required to accept the measured consumer.
Continue the agreed k-mer Pangrowth pilot, then combine selected updates with
the pending production reporting/resume test as planned. That test must confirm
the full graph report includes Gretl alongside existing QC, published links
resolve, disabled/default-on behavior remains correct and normal production
cache reuse works. This assessment does not close independent read-mapper,
private/accessory, SV or remaining topology-scope work.
