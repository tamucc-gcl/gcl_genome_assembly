# Bounded CREST Swave pilot acceptance — 2026-12-04

**PASS for the bounded method pilot**, controller 1582056, from
`swave-pilot-01.review.tar.gz`. Both native cases completed and all six tasks
cached on unchanged resume. This accepts the declared caller/adapter/evidence
route, not whole-genome scaling, exact breakpoints, biological truth or complete
population genotypes. [Method and scope](../docs/swave-pilot.md).

## Independent archive review

Extraction: `comparisons/swave-pilot-01-review`; audit implementation:
`comparisons/audit_swave_pilot.py`; retained result: the extraction's
`independent_audit.json`. Corrected local report previews:
`comparisons/swave-pilot-01-preview/{known,real}`.

- All six tasks completed without failures/retries. All six cached with unchanged
  task names/hashes on immediate resume. No graph construction or read alignment
  was rerun. Pinned Swave source archive, every tracked source file, trained model
  and native runtime metadata reconcile.
- Seven known-answer outcomes agree: the INS, DEL, INV, DUP, invDUP and DEL+INV
  cases produce their expected component classes; the one-SNP control produces
  no split SV. The previously observed tens-of-bp coordinate/length offsets and
  missing reference-column genotype remain explicit limitations.
- The production-input adapter inspected 34,933 raw records in the declared
  chr1_1:1–2Mb interval. It excluded 16,661 non-top-level records and 17,001 below
  the native 50bp allele-size eligibility; 1,271 were eligible. Twenty-four were
  selected by the declared hash ranks, with no event-class enrichment.
- The bundle contains 559 distinct selected graph nodes, ten audited haplotypes
  from five biological individuals, and native indexed source access. Every raw
  selected REF matches the retained complete reference chromosome. Every raw
  REF/ALT DNA string independently reconstructs from its exact oriented AT-node
  traversal and anchor. Source allele indexes, identity/phase mapping and all
  144 raw-to-GT projections reconcile. Full original GREF graph/VCF files are
  identified by source hashes rather than included in the review archive.
- Native output has **38 split allele-call records from 20 source sites**:
  26 INS, 11 DEL and one DEL+DUP, all with native PASS labels; four selected
  sites emit no split record. This is not a count of 38 independent biological
  loci. No real inversion-only or inverted-duplication call is established by
  this small interval; those classes are covered only by engineered controls.
- Every exported event/genotype field reconciles with the original native VCF
  in record order. No missing source allele is imputed and no source reference
  allele becomes an alternate call. Swave omits the reference input column in
  all 38 records. AC/AN agree with the caller's own partial GTs, but are not a
  complete ten-haplotype cohort denominator; native NS is likewise retained,
  not advertised as an independently validated called-individual count.
- All twenty original report links resolve. Actual rendered real/known R figures
  were inspected. Preserved native path-VCFs remain graph-path records, not
  ordinary sequence-allele VCFs or independent biological validation.

## Measured CREST resources

| Task | Native task runtime | Peak RSS |
|---|---:|---:|
| Real indexed input preparation | 38.5s | 403.2MB |
| Real native Swave call | 9.5s (9.20s in wrapper) | 1.1GB |
| Known native call | 4.9s | 475.2MB |
| Real report | 7.1s | 136.9MB |

Queue/environment-creation delay and controller input hashing are separate from
native task execution. These bounded measurements do not predict exhaustive
cohort runtime. No additional rerun of this pilot is needed.

## Reporting correction, with native evidence unchanged

Native Swave IDs are not unique across alternate alleles: the real output has
38 records but 20 unique IDs, eight of which occur more than once. Joining the
old normalized tables by native ID alone could multiply or misassign genotypes.

The report adapter now adds an `event_key`, native data-row index and raw-row
SHA-256; every genotype row uses that key. Native IDs, fields and VCF bytes are
unchanged. Exact repeated records also retain separate keys rather than being
silently deduplicated. Source parent IDs and `site_outcomes.tsv` make all 24
sites visible, including four explicitly labelled `no_native_split_record`
(not reference/absence). This is record accounting, not a new call/filter.

The correction was regenerated locally from the returned native files, audited
against all 38 records, and regression-tested with repeated IDs, identical rows,
distinct genotype assignments and a source site without calls. Both R previews
render from the same native measurements. No native CREST rerun is required for
this correction; future normal report generation picks it up.

## Integration decision

Keep Swave as an **optional, scope-labelled structural interpretation consumer**
of the matched raw graph/VCF. Preserve native labels and original/source ledgers;
do not use this pilot to claim exact breakpoints, read validation, whole-genome
truth or full-cohort genotype/frequency validation. Do not infer biological
reference state from an unreported site, or silently include the omitted
reference genotype in population statistics.

The agreed pilots are now complete. Next wire the accepted consumers and review
the combined pangenome report, retaining Swave/private evidence/Pangrowth scopes
explicitly. Bundle normal production publication/cache acceptance and any
larger Swave workload assessment with that work. A genome-wide default-on Swave
run is not justified solely by these 24 selected sites. Supplementary SyRI and
exact-coordinate validation remain separate where those claims are required.
