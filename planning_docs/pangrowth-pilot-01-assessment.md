# Full-CLIP Pangrowth pilot assessment — 2026-12-01

Native pilot acceptance: **PASS**, from `pangrowth-pilot-01.review.tar.gz`,
controller 1580501. Seven tasks completed with zero failed tasks or retries.
This accepts the standalone pilot, not a new production default. The returned
archive contains no native full-cohort resume run; the local seven-task fixture
and resume check remain the cache evidence.

## Identity and retained evidence

- Accepted CLIP OG SHA-256:
  `e7e623847e563bfd9c6f81c59448e22e553040451391aa8f289cf181c76dc352`.
  The same 1,959,912,899 graph bp, 7,749 paths, ten haplotypes and five individuals
  are used by the accepted Gretl and Panacus evidence.
- All 15 grouped FASTA traversal totals match accepted Gretl expectations.
  Each grouping preserves 7,749 records and 9,422,481,814 traversed bp; an
  individual's total is the sum of its haplotypes, with records kept separate.
- Haplotype and individual histograms give identical full-cohort unions for each
  k: 1,521,366,588 canonical 21-mers and 2,025,672,606 canonical 31-mers.
- Independently reconciled all 60 native curve values with exact occupancy-subset
  expectations, then reproduced all 90 combined report points and the validation
  table byte-for-byte. This checks the retained histogram-to-curve calculations;
  it is not a second independent full-genome k-mer count. Native small-fixture
  counts had already matched independently enumerated sequence k-mer sets.
- Source commit/archive SHA-256 match the pinned build. All four count-task binary
  hashes match the built binary. All seven linked report targets exist and are
  nonempty. The actual PNG was inspected; R 4.3.3, ggplot2 3.5.2 and readr 2.1.5
  match the pinned plotting environment.

## Measured cost

Task execution times below use trace `realtime`, not queue-inclusive duration.

| Task | Execution | Peak RSS |
| --- | ---: | ---: |
| Build | 6 s | 163.7 MB |
| Full-graph export/grouping | 15 m 35 s | 89.2 GB |
| Haplotype 21-mers | 1 m 33 s | 46.9 GB |
| Individual 21-mers | 1 m 37 s | 46.8 GB |
| Haplotype 31-mers | 3 h 31 m 22 s | 64.6 GB |
| Individual 31-mers | 3 h 4 m 13 s | 61.8 GB |
| Report | 7.6 s | 140.4 MB |

The run finished about 3 h 48 m after its first submitted task. Four count tasks
ran concurrently. All observed memory peaks fit their initial requests. The
31-mer tasks used about 1.35–1.92 CPU equivalents despite eight requested CPUs,
versus about 6.95–7.14 for the 21-mer tasks. The retained measurements do not
identify the cause of that performance difference; do not attribute it to shared
disk or promise that more CPUs will resolve it without a controlled benchmark.

## What the comparison adds

Full-cohort strict core, expressed as a percentage of each measurement's own
union (these denominators are different):

| Biological grouping | Panacus graph bp | Canonical 21-mers | Canonical 31-mers |
| --- | ---: | ---: | ---: |
| Ten haplotypes | 21.35% | 13.21% | 7.77% |
| Five individuals | 39.51% | 34.79% | 24.25% |

Normalized union accumulation is broadly similar, especially later in the cohort,
but exact shared k-mer content differs substantially from shared graph bp and is
sensitive to k. The comparison therefore adds sequence-sharing context rather
than simply duplicating Panacus. These percentages are not fractions of genome
base pairs or estimates of assembly accuracy. Neither curve independently tests
sequence absent from or clipped out of the input graph. They do not establish
graph correctness, and the lower 31-mer core is not itself a graph defect.

## Recommendation and next work

User decision, 2026-12-01: retain Pangrowth as an optional supplementary analysis,
disabled by default. Use 21-mers as the recommended low-cost comparison and
preserve 31-mers as an explicit sensitivity option given the measured cost.
Optional production integration remains planned; currently the accepted standalone
pilot provides this analysis. The pilot's two-k design has not changed. No
additional full-cohort rerun is required to assess these returned results.

Proceed with the requested QC report redesign. Present graph size/connectivity,
group representation/reuse and sharing/growth as distinct questions; restore
useful ODGI/Panacus figures and compare the earlier clustered Gretl presentation
with the current heatmap. Use readable units and explicit denominators, explain
which differences merit follow-up, and link to supporting evidence. Avoid an
invented overall quality score or universal thresholds. Read-to-graph consistency
remains a separate planned mapper pilot, not something these growth curves validate.
