# HiFi mapper native pilot assessment — 2026-12-03

**Native execution and retained-evidence reconciliation PASS.** Controller
1581405 completed all 17 tasks, with no failed tasks or retries, in about three
hours. This establishes full-graph execution, not a selected production mapper
or an independent biological accuracy benchmark. A full-size resume run is not
included; the earlier eight-task native fixture/resume check remains the cache
evidence.

Reviewed `C:/Users/jselwyn/Downloads/read-mapper-pilot-01.review.tar.gz`.
Local extraction is `comparisons/read-mapper-pilot-01-review`; independent raw-GAF
audit, per-read tables, summary and operation-aware R figure are retained under
`comparisons/read-mapper-pilot-01-audit`.

## Scope and independent checks

- Five contributing individuals, each sampled once: 10,000 HiFi reads per
  individual, 50,000 unique sampled reads / 799,494,277 sampled bp per mapper.
  No haplotype duplication of the read input and no Hi-C substitution.
- Paired mapper cases have identical read IDs/lengths, sampled FASTQ fingerprints,
  source FASTQ fingerprints and seed. The source/input ledgers agree with the graph
  contributor ledger; read IDs are also disjoint between the five individuals.
- Pilot Nextflow, Python and R source fingerprints match the current checkout.
  The Nextflow configuration matches after normalizing Windows CRLF to Linux LF.
- Every retained uncompressed GAF SHA-256 matches the reported checksum.
  Original record counts, mapped-read counts, per-read query interval unions,
  record matches and block lengths were independently recalculated from the raw GAFs
  and agree with the published evidence tables.
- The input GBZ fingerprint agrees throughout:
  `fdea859326a249653b6b4c4ad2db4289f8e5bce6e103aee5cba095571d53ee98`.
  Graph/index checksum manifests are identical across all cases. Source graph,
  indexes and FASTQs were excluded from the archive, so their actual contents
  were not independently rehashed locally; this limitation remains explicit.
- Both original rendered figures were visually checked and all report links exist.
  R versions agree with the pinned plotting environment. A separate operation-aware
  figure was generated and visually checked with R 4.3.3 / ggplot2 3.5.2.
- The new audit parses every unique native `cs` / `cg` edit script, checking
  query consumption, target consumption and match counts against the GAF fields.
  Known-answer checks cover substitutions, insertions, deletions, reverse query
  coordinates and overlap unions. No mapper was rerun and no alignment was filtered.

## Resource observations

| Measurement | Giraffe | GraphAligner |
| --- | ---: | ---: |
| Mapping wall minutes per individual | 2.00–2.16 | 35.04–36.37 |
| Mapping peak RSS, GiB | 47.5–51.5 | 109.9–119.8 |
| Mapping CPU hours, all five cases | 0.60 | 13.83 |
| Reads with any native alignment | 49,971 / 50,000 | 50,000 / 50,000 |

Giraffe indexing took 58.51 minutes and 124.57 GiB peak RSS; exporting the same
GBZ to GFA for GraphAligner took 0.92 minutes and 17.68 GiB. The shared index is
reusable. Read sampling took 23–40 minutes per individual, overlapping indexing,
because it deliberately scans the complete source FASTQ and verifies uniqueness.

Per-sample mapping was about 17 times faster with Giraffe. Including its one-time
indexing cost, summed native preparation-plus-mapping time was about 69 minutes
versus 179 minutes for GraphAligner, not a 17-fold difference for the complete
first run. These sums are not controller wall time: tasks overlapped and environment
creation/scheduling also contributed. There were no replicated speed trials or
controlled filesystem-cache states. The initial resource budgets were sufficient.

## Important reporting correction before production

The original report's numeric GAF interval unions are correct, but the label
“sampled query bp aligned” is too broad for comparing these emitters. Giraffe
includes terminal query-only sequence as insertions within its reported query
interval; GraphAligner often clips its intervals and can emit multiple records.
Thus the near-100% query span is not near-100% read-to-graph base pairing.

Native block-length conventions also differ in the observed records. For example,
one Giraffe record has query span / GAF block length 13,395, but its edit script
contains 6,350 matches, 241 substitutions, 6,804 query-only bases and 3,521
target-only bases. Its GAF block length is not the 16,916 edit-script alignment
columns. Do not compare the two native matches/block-length ratios as if they
were one standardized accuracy measure.

The operation-aware audit instead reports fractions of **all sampled query bp**.
“Paired” means a query base opposite a graph base (match or substitution), excluding
insertions and clipping. “Matching” additionally excludes substitutions. For
multiple records, take the union of the corresponding query coordinates, so
overlapping placements cannot multiply the number of counted query bases.
These are explicit edit-script coverage measurements, not new biological scores.

| Edit-script measurement, bp-weighted across individuals | Giraffe | GraphAligner |
| --- | ---: | ---: |
| Query bp paired with graph bp, union across records | 94.81% | 98.71% |
| Query bp matching graph bp, union across records | 94.70% | 98.58% |
| Matching query bp in the single most-matching record per read | 94.70% | 93.08% |

GraphAligner therefore does recover additional base-level coverage when all its
records are combined; this benefit must not be dismissed. It emitted 472,552
distinct records for 50,000 reads, with 6,857 reads having multiple records. There
were no exact duplicate GAF lines. The lower single-record total demonstrates
that the coverage gain does not establish better end-to-end placement. Split
alignments, alternative graph walks and repetitive mappings require more specific
interpretation. MAPQ is not assumed calibrated between tools. Neither result
establishes independent placement correctness or absence of private sequence.

The [VG GAF specification](https://github.com/vgteam/vg/blob/v1.76.1/doc/static/GAF.md)
defines the edit operations and optional fields. The
[Giraffe long-read guide](https://github.com/vgteam/vg/wiki/Mapping-long-reads-with-Giraffe)
also describes native alignment/soft-clipping statistics. These motivate using
explicit edit-script measurements rather than treating emitter-specific query
spans and native block lengths as interchangeable.

## Recommendation and next gate

Recommend **Giraffe for routine sampled read-to-graph QC**, with GraphAligner
retained as an explicit optional more expensive alignment method / follow-up.
The subsequent [selection tests and decision](read-mapper-selection-01.md) select
Giraffe for that role after the user authorized testing and choosing. This is not
yet an enabled production route. Giraffe provides near-complete read detection, substantially
lower resource cost and more matching bp in a single record on this dataset;
GraphAligner offers greater union coverage across all emitted records.

Before production integration:

1. Make operation-aware paired/matching fractions and unambiguous denominator
   labels the report evidence contract. Keep native GAF fields available as native
   fields. Retain clipping/query-only, fragmented/multiple-record and missing-MAPQ
   information without inventing a universal pass/fail threshold.
2. Keep source reads grouped by individual, share indexes across those individuals,
   make resource settings configurable and retain ordinary Nextflow cache boundaries.
   Do not introduce automatic heuristic rerouting to a second mapper.
3. Verify any GBZ-to-chromosome/component coordinate translation before presenting
   regional support. OG IDs cannot simply be substituted. Whole-graph sampled
   metrics alone do not satisfy private/accessory-region absence testing.
4. Integrate the selected method and perform a combined production publication /
   resume check with the accepted component/QC consumers. Existing graphs, indexes
   and alignments should be reused wherever the interface permits; no new mapper
   search is needed to correct this pilot's statistics.

The standalone pilot's native execution is accepted; the initial report's
cross-mapper span/identity interpretation is not accepted as the production
measurement contract. Swave/SV and private/accessory work remain subsequent
analyses, not completed outputs of this pilot.
