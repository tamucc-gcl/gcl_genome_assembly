# Routine graph-read QC mapper selection — 2026-12-03

**Decision: select Giraffe for routine sampled HiFi graph QC. Retain GraphAligner
as an explicit optional alignment method.** The user authorized completing the
tests and choosing the method. This closes method selection; it does not claim
the production workflow is already wired to run it.

The purpose is affordable consistency evidence from contributing individuals'
reads, with transparent weak/partial alignments. It is not an independent mapper
accuracy study, an automatic graph pass/fail call, or proof of private-sequence
absence. No universal biological threshold or automatic second-pass routing is
introduced by this choice.

## Tests performed

### 1. Full-graph native execution and cost

The [accepted native pilot](read-mapper-pilot-01-assessment.md) mapped identical
10,000-read subsets for each of five individuals. All 17 tasks completed; raw
GAF checksums, sample scope, denominators and native measurements independently
reconciled. Giraffe mapping took about 2 minutes / 47–52 GiB per individual;
GraphAligner took 35–36 minutes / 110–120 GiB. Reusable Giraffe indexing took
58.5 minutes / 124.6 GiB once. No new full-graph mapping was needed for selection.

The earlier native eight-task cache/resume test passed. The returned full-graph
archive itself contains a successful first run, not an additional full-size resume.

### 2. Paired real-read comparison, using retained edit scripts

`tests/compare_mapper_selection.py` compares the independently audited query-base
tables, with identical per-individual read IDs and lengths, preserving all 50,000
reads. Source hashes and per-read results are retained in
`comparisons/mapper-selection-01`. Record-count groups below are descriptive
partitions of native output, not new filtering criteria or claims that the reads
are statistically independent biological replicates.

| GraphAligner record group | Reads | Giraffe matching query bp | GraphAligner matching query bp |
| --- | ---: | ---: | ---: |
| One record | 43,143 | 99.860% | 99.815% |
| Multiple records | 6,857 | 62.311% | 90.817% |
| All reads | 50,000 | 94.701% | 98.578% |

Denominator: all sampled query bp within each group. Numerator: union of query
positions matching graph bases in native `cs` / `cg`, so overlapping placements
do not multiply query bases. GraphAligner adds a net 31,001,296 matching query bp
overall; its multiple-record group adds 31,316,147, while its one-record group
has 314,851 fewer matching bp than Giraffe. This establishes where the net gain
comes from, not that all multiple records are chimeric or all extra placements
are correct.

GraphAligner produces more matching bp for 10,585 reads; Giraffe for 32,308; the
remaining 7,107 tie. Among the 29 reads without a Giraffe alignment, GraphAligner
matches 30.8–62.5% of query bases per read (median 48.8%); these are partial
recoveries rather than 29 demonstrated complete placements. No MAPQ threshold is
used to decide the winner, because MAPQ is not assumed calibrated between tools.

### 3. Native known-answer placement and operation checks

`tests/mapper_selection_checks.py` builds a deterministic two-chromosome graph
with two haplotype walks, an alternative SNV, a 1-kb insertion and two genuine
repeat copies. It generates 13 read controls per mapper, covering exact unique
placement, reverse orientation, alternative alleles, repeat-spanning anchors,
an unanchored repeat, deterministic 0.5% substitutions, random off-graph sequence,
a disconnected chimera and an off-graph tail.

Both actual pinned binaries (VG 1.76.1 and GraphAligner 1.0.20) were run with the
same native presets as the large pilot. Evidence and exact commands are retained
under `comparisons/mapper-selection-01`.

- Both methods mapped every unique and anchored variant/repeat control to the
  allowed known graph locus. The ambiguous repeat was permitted to map to either
  real copy; GraphAligner emitted both, Giraffe one. Neither is called wrong for
  that ambiguity.
- Every mapped native edit script was checked against the actual read bases and
  the concatenated, correctly oriented graph-node sequence, including query/target
  consumption and exact match/substitution/insertion/deletion content. All checks
  passed. This also verifies graph/read coordinate handling on the controls.
- Exact unique 8-kb controls have 8,000 paired/matching bp with Giraffe and 7,997
  with GraphAligner. The substitution controls have 7,960 matching bp with Giraffe
  and 7,957 with GraphAligner, agreeing with the 40 deliberately introduced changes
  and GraphAligner's three-base end clipping.
- The 8-kb chimera has one 4,000-bp matching record with Giraffe and two records
  covering 7,994 matching bp with GraphAligner. This is a concrete demonstration
  of why greater union coverage need not imply a better single continuous placement.
- Giraffe leaves the random negative read unmapped. GraphAligner emits a 9-bp
  incidental exact match with MAPQ 60, covering 0.1125% of that read. An initial
  overly strict assertion that a negative must have no emitted record exposed
  this behavior; the final harness reports the negative diagnostically instead
  of inventing a minimum-alignment-length threshold or declaring every hit a
  true represented read. This is an important limitation of “any alignment” and
  MAPQ-only QC. It is not a population-level false-positive-rate estimate.
- Both methods match 6,001 bp of the 8-kb absent-tail control: the first nominally
  absent tail base happens to match the adjacent graph base. The harness reports
  that result rather than asserting an artificial exact 6,000-bp endpoint.

These are bounded implementation and behavior controls, not a replacement for
large independent truth benchmarks. The large pilot establishes this project's
practical resource behavior; the small controls establish that the proposed QC
measurements have the intended meaning on known cases.

## Why this selects Giraffe

Giraffe gives the required routine per-individual read consistency evidence at
substantially lower mapping cost and memory, with essentially equal coverage for
the one-record majority. Both methods pass the known-placement controls.
GraphAligner's additional multi-record coverage is real and useful for explicitly
investigating fragmented/ambiguous alignments; it does not justify running both
methods routinely for this QC purpose.

This does not establish that Giraffe is universally more accurate or that its
lower coverage on the multiple-record group proves graph sequence is missing.
The latter can reflect mapper limitations, repeats or split reads as well as graph
representation. The report must preserve that distinction.

## Remaining implementation work, separate from selection

1. Use operation-aware paired/matching query fractions and explicit query-only /
   unrepresented-query accounting. Keep native query spans and block lengths
   labelled as native measurements; do not present their cross-mapper ratios as
   standardized accuracy. Retain multiple-record and MAPQ-availability information.
2. Wire the selected routine route into graph QC with shared compatible indexes,
   one read subset per individual, configurable resources, retained alignments and
   ordinary resume boundaries. Keep GraphAligner explicit and optional, with no
   automatic heuristic escalation.
3. Validate GBZ node/path translation to chromosome/component coordinates before
   presenting regional read support. Original ODGI IDs are not assumed equivalent.
   This is an integration requirement, not another contest to select a mapper.
4. Check combined report publication, links and resume with the accepted graph QC
   consumers. Reuse expensive existing pilot evidence where compatible. Then
   continue the agreed Swave/SV and private/accessory sequence work.

No further whole-graph mapper comparison is required to choose the routine method.
