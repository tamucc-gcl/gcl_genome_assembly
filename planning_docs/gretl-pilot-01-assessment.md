# Gretl regional pilot review — 2026-12-01

Technical acceptance: PASS for the measured regional scope, from
`gretl-pilot-01.review.tar.gz`, controller 1579798. Four tasks completed with no
failures or retries. Default production adoption is not accepted by this review.
Recommendation: retain the optional pilot and consider a curated QC heatmap using
validated measurements already available. User decision on integration remains
open at that review; clearer presentation is a valid benefit even without new measurements.

Subsequent user decision, 2026-12-01: enable Gretl by default in addition to
existing graph QC and include its curated heatmap. Whole-CLIP implementation
is now wired in; [full-size acceptance instructions](../docs/gretl-pilot.md#whole-graph-integration).
The earlier recommendation below is retained as review history, not an instruction
overriding the user's choice. Full-size acceptance remains pending.

## Performance and reproducibility

- Native extraction, disposable input compaction and preparation: 32m11s, 106 GB
  peak RSS. This includes hashing/loading the original graph and preparing the
  compact input; it is not Gretl runtime.
- Gretl graph plus grouped-stat commands: 0.314s for haplotypes and 0.280s for
  individuals, measured by the wrapper. Small-process Slurm RSS sampling can miss
  peaks; wrapper child-process peaks were about 32–34 MiB. These regional costs
  do not establish whole-graph scalability or memory requirements.
- Report/R task: 2.2s native realtime, 134.3 MB peak RSS.
- Both runs report Gretl 0.1.1, executable SHA-256
  `6847d28c2df54295776e70ae42c92f13a340ccc0fcde0db48ccee52706afe16b`.
  All four recorded runtime-source fingerprints match local code after line-ending
  normalization. Pinned native R environment versions were retained.

## Evidence checks

The region is reference Sde-CMat_203_hap1, chr1_1:1,000,000–2,000,000, with native
ODGI context setting 1 and no path-fragment merging. Retained native ODGI counts
and Gretl graph counts agree: 74,125 nodes, 80,444 edges, 1,001,038 graph bp and
67,612 path fragments. The reference path traverses all extracted nodes exactly
once; this is a reference-sequence-conditioned regional subgraph, not a complete
whole-locus collection of alternate sequence.

All 67,612 identity rewrites reconcile with the input assembly ledger. The special
reference haplotype is assigned to the correct individual. Ten haplotype groups
and five individual groups are represented. All 30 plotted values agree with the
retained GFA-derived expected counts and native Gretl tables. Individual traversal
totals equal the sum of their two haplotypes; summed haplotype node traversals
agree with the native ODGI step count. All 14 report links resolve in the archive.
The regional GFA copies were intentionally excluded, so they were not independently
reparsed locally; these checks reconcile the retained producer evidence.

The degree discrepancy reproduces exactly: native Gretl divides twice the edge
count by 74,126 instead of 74,125. It reports 2.170466503 rather than
2.170495784. The difference is small at this size but remains a real denominator
issue, not a biological discrepancy. The duplicate normalized Depth columns are
also present. Neither is promoted into the pilot figure. The released haplotype
flag issue was previously reproduced on a known-answer fixture; explicit audited
PanSN grouping avoids that flag without altering vendor code.

## Interpretation and presentation

The R-rendered figure is readable. All haplotypes have distinct/traversed ratio 1
in this extraction. Lower individual ratios reflect overlap between the included
haplotypes as well as any within-path repeats; they are not evidence of assembly
duplication or error. The large differences in regional traversal length are
conditioned on the extraction, path fragmentation and reference-node sharing;
they are not whole-genome completeness, missing-sequence or genetic-distance
estimates. Inverted-node counts also depend on graph orientation conventions.

To evaluate the user's presentation criterion, ran the unmodified plotting
scripts shipped with the pinned Gretl package locally on the returned tables:
`path.py` and `stats_path.py` for both groupings. Inspected their native heatmaps
and scatter plots, retaining PDF and PNG copies under the ignored local review
directory. No pipeline renderer was changed to Python. Runtime library versions
and plotting-script fingerprints are recorded beside those outputs.

The default heatmap divides each metric by its maximum, drops median columns,
removes columns containing missing values and clusters metrics and groups. It is
a useful overview design, but includes duplicate/closely related columns, the
Depth labeling issue and node-ID jump metrics. Their presence affects clustering;
the dendrogram is not a phylogeny or a calibrated QC score. The default scatter
labels `Covered sequence [%]` despite showing a 0–1 fraction, and does not label
individual points. These are presentation limitations, not reasons to reject
every underlying measurement or the tool as a whole.

## Recommendation and remaining work

This pilot demonstrates working regional statistics, correct audited grouping
and inexpensive Gretl execution once an input is available. It does not yet show
enough reliable additional value to justify making Gretl a default dependency.
Its heatmap concept can be applied to curated existing ODGI/Panacus measurements
with explicit units and weighting, avoiding duplication and layout-dependent
columns. This would be a presentation change, not a new biological analysis.

Retain the optional pilot and results. Do not infer whole-graph resource cost from
this region or schedule a full-graph Gretl run merely to reproduce overlapping
metrics. After the user's integration decision, continue the agreed k-mer
Pangrowth comparison and combine selected additions with the pending production
report/resume acceptance. No production Gretl flag is enabled by this assessment.
