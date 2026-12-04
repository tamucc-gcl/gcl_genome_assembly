# Swave pilot local acceptance — 2026-12-04

**Local PASS; bounded CREST biological-data acceptance pending.**
Implementation/command/scope: [Swave pilot](../docs/swave-pilot.md).
This does not enable main-pipeline SV interpretation or certify cohort genotypes.

## Native checks completed

- Swave1.6 source revision `30f565cdc2d4dd231636e6e412bb08710fb70018`,
  source archive and trained model fingerprinted. All tracked source files match
  the immutable archive; unchanged preparation preserves source and JSON mtimes.
- The exact declared `environments/swave_pilot.yml` was installed independently
  and used in the final native pipeline test: Python3.7.9, CPU PyTorch1.10.1,
  NumPy1.21.6, PySAM0.21.0, OpenCV4.5.5 and Matplotlib3.5.3. The modern-host-only
  ELF stack-flag compatibility adjustment is documented separately from source,
  model and evidence. No upstream Python/model changes are made.
- Two input-preparation tasks, two native calls and two R-report tasks completed
  through Nextflow23.10.1. All six tasks cached on immediate unchanged resume.
  Native known-answer calling took about three seconds locally; this does not
  predict biological graph extraction or exhaustive cohort calling time.
- All six engineered SV/component outcomes match: INS, DEL, INV, DUP, invDUP
  and DEL+INV. The one-SNP control has no split SV. Missing fixture genotypes
  remain missing. Fixtures include sequence-validated walks and corresponding
  GFA links; the raw allele VCF is engineered, so graph-construction sensitivity
  is not assessed by these tests.
- Truth retains reference intervals, insertion boundaries, component bp and net
  sequence change separately. Native reported coordinates/lengths are retained:
  engineered 1000bp events are reported around 971–991bp; the 2000bp inversion
  is 1981bp. These checks do not claim base-resolution breakpoints.
- Native reference-column genotypes remain missing even for source GT=0; native
  AF/AN/NS are not substituted for whole-cohort population measurements. This is
  an explicit adoption limit, not silently repaired/imputed output.
- The actual real-input adapter was exercised on an engineered indexed raw VCF
  and matching graph/reference. Native tabix and sequential paths produced
  byte-identical selected source records, projected GTs and ledgers. Independent
  boundaries test padded hap2, missing/partial/unphased GT, FORMAT field order,
  and rejection of called unobserved phases or incompatible ploidy.
- Source and earlier prepared outputs stayed unchanged after native inference;
  adjacent FASTA indexes live in the calling task. This prevents a false cache
  pass caused by ignoring source/input mutations.
- Both real rendered R figures were inspected and report links resolve. The
  "real" route in local tests uses an engineered insertion to test the adapter;
  it is **not** a result from the fish production graph.
- Configuration tests verify matched GREF manifest roles, exact FASTA hashes,
  source/model fingerprints, stable unchanged timestamps and corrupt-archive
  rejection. Shell syntax and whitespace checks pass.

## Retained local proof and next gate

Ignored proof material: `comparisons/swave-pilot-native-review/results`,
`comparisons/swave-native-accepted-runtime` and the native Linux validation root
`/home/jselwyn/.cache/gcl-swave-pilot/integration-checks`. Tests are retained in
`tests/test_swave_pilot.py`, `tests/check_swave_preparation.py`,
`tests/setup_swave_pilot_checks.py` and `tests/run_swave_pilot_checks.sh`.

The CREST launcher prepares the exact matched GREF graph/raw-VCF pair and up to
24 eligible top-level sites in chr1_1:1–2Mb, runs both cases and unchanged resume,
then collects native calls, input provenance, figures, logs and traces. It makes
a diagnostic archive on failure. Review actual source contracts, biological
class/quality behavior, genotype limits and resources before choosing production
scope. Keep the existing optional SyRI evidence supplementary and postpone final
combined report redesign until the component decision is made.
