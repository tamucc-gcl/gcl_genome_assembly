# Private/accessory evidence pilot 01 — 2026-12-03

**Partial acceptance**, controller 1581612, from `private-evidence-pilot-01.review.tar.gz`.
Graph-window generation, assembly comparisons, presentation and unchanged resume
pass. Full-read k-mer evidence did **not** run: a preflight parser defect marked
all five databases unavailable. Do not treat the launcher's overall `PASS` as
acceptance of that unexecuted branch or production integration.

## Independently checked evidence

Local extraction: `comparisons/private-evidence-pilot-01-review`.
The independent audit is `comparisons/audit_private_evidence_pilot.py`, with
results in the extraction's `independent_audit.json`.

- Twelve successful tasks, zero failures/retries, then all twelve cached with
  identical task names and hashes. First Nextflow execution took about 43 minutes
  including scheduling; input-preparation/hash time is outside that measurement.
- The full biological CLIP scan took 34m27s and peaked at 4.4GB RSS. All accepted
  distinct graph-bp totals agree with the preceding Panacus acceptance:
  1,959,912,899 total bp; 839,072,209 H=1 bp; 862,583,548 I=1 bp (includes H=1);
  23,511,339 I=1/H>=2 bp; 323,014,575 shared-accessory bp.
- CTlk's two haplotypes contributed 50 windows per candidate class each: 300
  candidates, 297 one-to-one core controls and three explicitly missing controls.
  There are 597,000 sampled occurrence bp and 595,038 distinct sampled graph bp.
  Every query's length, coordinate span and DNA hash reconcile. Control pairing
  is unique and preserves assembly, source sequence and window length.
- Ten full-assembly searches produced 5,970 window/target rows. Every retained
  native PAF's explicit CIGAR was independently parsed; query-base unions,
  matching counts, target/query consumption, block sizes, record counts and best
  record measures reconcile with the evidence tables. Source/sister/other
  identity relations and report/table collection also reconcile.
- Assembly tasks used 28.9–33.4 seconds native task runtime and 5.4–8.7GB peak
  RSS, including input checks, indexing and mapping. Mapping alone can be shorter;
  queue delay is not native search time. These are bounded-query measurements,
  not whole-genome all-vs-all alignment estimates.
- Eight report links resolve to nonempty targets. The real rendered assembly
  recovery figure was inspected; no read-kmer figure is claimed to exist.

Sampled graph-private windows frequently recover in other assemblies (median
matching-query fraction across other-individual target pairs: 0.994 for H=1,
0.9885 for I=1/H>=2). This is descriptive evidence about the sampled windows,
not an estimate of genome-wide biological novelty. It confirms the need to
keep graph membership separate from sequence exclusivity and locus validation.

## Defect and follow-up

All five read-availability rows say `No closing quotation`. The retained
`BUILD_MERYL_DB` script contains the shell comment `sample's QC reads`.
`shlex.split(command)` parsed that comment as executable quoted text. The
checker now uses `shlex.split(command, comments=True)`, preserving validation
of executable count arguments. A regression fixture contains the exact comment
form, multiline count command, version-record shell expression and a misleading
`forward` word in the comment. It verifies acceptance of canonical counting,
rejection of an actual executable `forward` argument, stable JSON timestamps
and rejection of changed assembly identity. Focused tests pass.

Only the preflight checker and its regression fixture changed; graph/evidence
helpers, native process definitions and scientific parameters are unchanged.
After syncing, resubmit the same launcher against **the same comparison
directory**. The window task receives only graph/selection settings, not read
availability, and assembly tasks receive their own target metadata. Therefore
the scan and ten assembly comparisons should reuse their existing cache.

The intended new work is bounded query-kmer counting, queries against every
successfully verified retained full-read database, and the updated report.
Full HiFi source hashing occurs during preparation and can take time before
Nextflow submits tasks. If all five databases pass subsequent checks, the
workflow will have 18 tasks total and the unchanged follow-up should cache all
18. The read-database query time/memory and evidence reconciliation remain open
acceptance gates; no full read-database rebuilding is requested automatically.

Keep the order private/accessory completion → Swave/SV pilot → final report
review. Do not enable this bounded pilot as a complete production private-region
validation workflow yet.
