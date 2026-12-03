# Full-size production read-QC consumer acceptance — 2026-12-03

**PASS**, controller 1581570, from `read-qc-integration-01.review.tar.gz`.
All 19 tasks completed with zero failures/retries. The immediate unchanged
resume cached all 19 tasks, with identical task names/hashes. First-pass task
execution and publication took about seven minutes including scheduling.

This accepts the production read-QC module's full-size import, reference
annotation, operation-aware summaries, R presentation and resume. It does not
claim the later combined `main.nf` production/report acceptance is complete.

## Independent archive checks

Local extraction: `comparisons/read-qc-integration-01-review`.
`independent_audit.json` records the reconciliation; the audit implementation is
`comparisons/audit_read_qc_integration.py`.

- Five individuals, one 10,000-read subset per individual: 50,000 reads and
  799,494,277 sampled query bp. Read IDs/lengths agree with the sampling ledgers.
- All five compressed GAFs are byte-identical to the accepted original Giraffe
  pilot results. GAF and read-ledger checksums agree with the current report.
  Sampling identities, source/sample fingerprints and seed agree with the pilot.
- Index reuse and alignment reuse are explicit in every relevant metadata file.
  No native indexing or remapping was needed. The retained original command/time
  records are labelled as original measurements, not import-task runtimes.
- Every read's paired/matching query-bp counts match the earlier independently
  implemented raw-GAF operation audit. Substitutions, not-paired bases and total
  query-bp denominators reconcile exactly. Aggregate paired bp are 757,969,726
  (94.806%); matching bp are 757,125,883 (94.701%). There are 49,971 reads with
  any native alignment. These are descriptive consistency measurements.
- Per-read chromosome footprints reconcile exactly with per-case and combined
  chromosome counts. Each individual contributes exactly 10,000 counts, including
  explicit zeros and unmapped/unassigned categories. There is no read duplication
  across chromosome bins.
- All five reference-scope records agree: 146,030,697 internal GBZ nodes, 15
  reference paths, reference assembly `Sde-CMat_203_hap1`, labels chr1–chr15 and
  the same accepted biological CLIP GBZ fingerprint:
  `fdea859326a249653b6b4c4ad2db4289f8e5bce6e103aee5cba095571d53ee98`.
- Native annotation reports 59,564,564 nodes absent from the selected reference
  paths and zero nodes shared between different reference-chromosome labels.
  These are node counts, not bp fractions, contamination calls or proof of
  private sequence. Read footprints with no reference-path nodes stay explicit.
- All 33 detailed-report links target existing nonempty files. Both actual R
  figures were visually inspected: labels, accounting bars, chromosome order,
  legend and zero/unknown categories are readable. Plotting versions match the
  declared R 4.3.3 / ggplot2 3.5.2 / readr 2.1.5 / jsonlite 2.0.0 environment.
  NumPy is 1.26.4; observed Python is 3.11.16, within the declared 3.11 environment.

The archive excludes the full GBZ/GFA, index binaries and annotation arrays.
Their provenance and successful native validation are reviewed; no independent
local graph rebuild or reconstruction of the node-label arrays is claimed.
In particular, matching OG/GBZ node counts does not establish equivalent IDs.
The consumer uses its own exact-GBZ internal-ID export and does not substitute
the original OG IDs.

## Measured new work

| Task | Native elapsed | Peak RSS |
| --- | ---: | ---: |
| Index verification/import | 2 min 2 s | 38.9 MB |
| Reference-node annotation | 2 min 12 s | 2.4 GB |
| Per-individual summary | 8–13 s | 1.7–1.8 GB |
| R report/figures | 4.5 s | 156.9 MB |

Sample imports take 17–52 seconds; alignment imports take under a second each.
Trace durations also include scheduling/wrapper time and differ from these
native elapsed values. The existing allocations are sufficient; no resource
change or new benchmark is warranted by this run.

## Decision and remaining gate

Close the full-size sampled HiFi read-QC consumer acceptance gate. Giraffe remains
the default and GraphAligner the explicit optional alternative. Keep the imported
pilot sources while its handoff option is configured, as documented in
[production read-QC usage](../docs/pangenome-read-qc.md).

No further mapper comparison or read-QC rerun is needed now. Continue with the
agreed **Swave/SV known-answer evaluation and bounded pilot**, then
private/accessory evidence. The final combined production run must still check
normal `main.nf` invocation, actual main/species report publication and resume
with the accepted graph-QC/component/read-QC consumers. Physical reference
coordinate projection, normalized read depth and private-region absence testing
are not delivered by these chromosome footprint counts.
