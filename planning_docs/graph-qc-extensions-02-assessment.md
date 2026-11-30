# Retained graph-QC and variability pilot — 2026-11-30

Native computation/evidence accepted from `graph-qc-extensions-02.review.tar.gz`,
controller 1579545. Seven tasks completed, with zero failures or retries.
Normal main-workflow report integration and production resume are still pending;
this acceptance does not close all of categories 10/13.

## Runtime and identity

| Task | Native realtime | Peak RSS |
| --- | --- | --- |
| Retained coverage/construction-GAF summary | 12.3 s | 70.2 MB |
| Carrier extraction and subset enumeration | 8 min 2 s | 5.7 GB |
| Native CLIP degree | 30 min 9 s | 92.8 GB |
| Degree histogram summary | 1 min 25 s | 21.5 MB |
| Three R rendering tasks | 2–6.7 s each | 156–164 MB |

Controller submission through task completion was about 33 minutes. These are
observed measurements, not a general runtime guarantee. Retain current memory
limits; no extra node-worker or database-staging scheme is justified here.

The original CLIP OG SHA-256 matches the accepted first pilot:
`e7e623847e563bfd9c6f81c59448e22e553040451391aa8f289cf181c76dc352`.
The measured graph has 146,030,697 nodes; degree sum 405,387,388 equals twice the
accepted edge count 202,693,694. Mean degree is 2.7760422728, range 1–18.
The degree histogram and summary reconcile exactly.

## Evidence checks

- Independently enumerated all 1,023 nonempty haplotype subsets and 31 nonempty
  individual subsets from retained carrier patterns. Means, population SD of
  the finite subset distribution, discrete 2.5%/97.5% quantiles and combination
  counts agree. Full-cohort spread is zero as expected.
- Carrier histograms reconcile exactly with both retained Panacus histograms.
  Both groupings cover 1,959,912,899 distinct graph bp. Folding the ten haplotypes
  into their five recorded individuals reproduces the retained individual masks.
  Every individual has two observed haplotypes. This does not establish that all
  biological sequence was assembled or represented in CLIP.
- All 40,191 construction-GAF records are accounted for across ten assemblies.
  Unique versus summed query span, overlapping span and score ratios reconcile
  internally. Fifteen construction partitions are retained. The source GAF and
  full node-degree table are not included, so their complete source records were
  not independently reparsed locally. Native producer execution is recorded.
- All 22 Markdown links are accounted for: 21 targets are present; the native
  `degree_nodes.tsv.gz` target is deliberately excluded from the review archive
  by the launcher and remains published on CREST.
- Runtime file fingerprints agree with reviewed local code after normalizing
  Windows line endings. The sole subsequent runtime change is the R axis fix.
  Pinned native R 4.3.3, ggplot2 3.5.2, readr 2.1.5, patchwork 1.3.0 and scales
  1.3.0 are recorded in the returned outputs.

Actual figures inspected: growth variability and retained evidence are readable.
The original node-degree logarithmic y-axis crowded its automatic labels near
the top. Replaced these with explicit powers-of-ten breaks and rounded compact
labels; rendered and inspected PNG/PDF using the returned histogram. No evidence,
alignment, membership, filtering or biological calculation changed. Existing
cached native measurements remain usable; only rendering needs refreshing.

## Independent-tool method check

Added `tests/test_pangenome_heaps_native.py` and exercised pinned ODGI 0.9.4.
Ten thousand native permutations per grouping on a known graph agree with exact
carrier-union outcomes and expected means within a broad Monte Carlo tolerance.
The example includes repeated node traversal, multiple paths per haplotype,
individual grouping and unrepresented sequence. Only the disposable fixture is
ID-compacted, as required by ODGI heaps 0.9.4. This is an independent-tool check
on a known example, not a full-cohort heaps rerun or population-CI validation.

The user accepted retaining the implementation based on established subset
sampling principles. Bands remain **observed-cohort subset variability**;
population and fitted-parameter confidence intervals are not claimed. Fits and
the configured open/closed convention retain their descriptive interpretation.

## Next gate

The user chose to run the [Gretl pilot](../docs/gretl-pilot.md) first so any useful
additions can be integrated together. Better presentation of existing QC counts
as a potential benefit alongside additional measurements. After that pilot,
refresh rendering during the ordinary production resume and verify collection
into the main report, published links and cache reuse. Standalone pilot task
caches do not automatically become production task caches. No assembly/Cactus
rebuild is required to develop these consumers. FULL topology beyond retained
accounting, any additional chromosome topology scope and independent read-mapper
comparison remain explicit follow-up work. Gretl remains experimental until its
pilot is reviewed; do not silently enable it in production.
