# Bounded private/accessory evidence pilot acceptance — 2026-12-04

**PASS**, controller 1581723, from the final
`private-evidence-pilot-01.review.tar.gz`. This closes the bounded CTlk pilot,
including full-read evidence and ordinary unchanged cache reuse. The earlier
preparation failures are documented in the [initial assessment](private-evidence-pilot-01-assessment.md).
It does not claim production wiring, cohort-wide focal-window selection,
exhaustive private-sequence validation or biological novelty.

## Independent evidence checks

Local extraction: `comparisons/private-evidence-pilot-01-final-review`.
Audit: `comparisons/audit_private_read_evidence.py`; retained result:
`comparisons/private-evidence-pilot-01-final-review/independent_audit.json`.

- All 86 previously audited window/assembly files are byte-identical. The
  accepted scope remains 597 windows: 300 candidates plus 297 one-to-one core
  controls, with three explicitly missing controls. Ten assembly targets provide
  5,970 comparisons; graph carrier histograms and native PAF accounting remain
  reconciled from the preceding independent audit.
- All five existing full-individual HiFi meryl databases are now available.
  Metadata records original read paths, source hashes, native staging-record
  hashes, canonical count arguments, k=21, index fingerprints and inventory.
  No full-read databases were rebuilt for this pilot.
- All five native meryl versions are 1.4.2; native statistics identify k=21.
  Every intersection log puts the individual read database first and bounded
  query database second, retaining read multiplicities.
- Independently reconstructed canonical query sets from the retained FASTA,
  normalized both printed strands, and read every sparse native count. Printed
  canonical keys are unique, positive and belong to the query set. Every one of
  the **2,985 window/individual rows** agrees for valid positions, distinct-mer
  denominator, detected mers, detected fraction and zero-inclusive mean, median
  and maximum multiplicity. Source/individual/control identities also reconcile.
- Every window has 980 valid 21-mer positions; distinct-mer denominators range
  from 243 to 980, demonstrating why occurrence and distinct-mer denominators
  must remain separate. These windows contain no invalid-position exclusions;
  N-containing/no-valid-mer behavior remains covered by the known-answer tests.
- The combined report table contains exactly the five native evidence tables.
  All ten Markdown links resolve to nonempty files. Both actual rendered
  assembly/read figures were inspected. A small R-only read-figure layout fix
  wraps category labels and uses two facet columns to avoid label collisions;
  evidence calculations and tables are unchanged.
- First pass: eleven graph/assembly tasks cached; seven new tasks succeeded
  (bounded query counting, five read-database queries and reporting), with zero
  failures/retries. Immediate unchanged resume: **all eighteen tasks cached**,
  with identical task names and hashes.

## Measured cost

The new Nextflow execution took about four minutes including scheduling.
Input preparation and full-source hashing happen before Nextflow and are not
included in that figure.

| Stage | Native task runtime | Peak RSS |
|---|---:|---:|
| Bounded query k-mer counting | 0.496s | 276.3MB |
| Each full-read database query | 24.7–29.8s | 2.3GB |
| Report and R figures | 2.9s | 169.9MB |

The previously accepted graph scan was 34m27s/4.4GB; each bounded full-assembly
task was 28.9–33.4s/5.4–8.7GB. This bounded design does not need nucleotide-search
style exclusive-node workers. Do not extrapolate these query times to exhaustive
whole-genome private-sequence searches. No additional CREST acceptance run is
needed for this focal pilot.

## Interpretation and next gate

All tested CTlk windows have every distinct query 21-mer present in CTlk's full
read database. That supports their constituent sequence in the focal individual's
unphased reads; it does not prove haplotype phase, locus/adjacency or exclusivity.
Many graph-private windows also have substantial other-individual support, in
agreement with the assembly recovery evidence. No novelty/removal verdict or
copy-number normalization is justified or introduced.

Keep the accepted measurements and their limits. Next is the **Swave/SV pilot**,
starting with known-answer event classes and a bounded real-graph region. Normal
pipeline wiring/cohort scope and the final combined report acceptance remain
explicit work; make final report design changes after the remaining components,
as agreed. The small figure-spacing fix can be previewed locally from retained
evidence and needs no native evidence rerun.
