# Bounded Swave/SV evaluation

This documents the bounded method pilot. The accepted caller now also has an
optional `main.nf` consumer; see [combined integration](pangenome-integration.md).
It preserves explicit region/site scope and existing variant exports. No
assembly or graph reconstruction is required to consume the accepted inputs.

## Current status — 2026-12-04

The [bounded CREST pilot passes](../planning_docs/swave-pilot-01-assessment.md):
all seven known-answer outcomes, exact input/GT adaptation, 38 native split
records from twenty of the 24 selected source sites, and all six cached tasks.
Real input preparation took 38.5s/403.2MB; native calling took 9.5s/1.1GB.
No further rerun of this pilot is needed. Production wiring and larger-workload
assessment remain separate from this bounded acceptance.

The report adapter now uses unique `event_key` values to link allele records and
genotypes because native IDs can repeat. It also retains every selected source
site in `site_outcomes.tsv`, including those with no split call. Original calls,
native labels and genotypes are unchanged. This metadata correction was tested
and rendered locally from the returned evidence. Integration should remain
optional/scope-labelled; do not infer complete cohort frequencies or exact
breakpoints from this pilot.

## Method and scope

The native caller is **Swave 1.6**, immutable revision
`30f565cdc2d4dd231636e6e412bb08710fb70018`.
The source archive SHA-256 is
`56becf5d0300d4eaad677b707bdffe9ba41af1708b3b6931e2a90b2db55bf09f`;
trained model SHA-256 is
`bc9d4c41cb6256a161b57f57be39e19fb04eb7eec8469c5340a9488c3ccb296e`.
Source/model verification precedes calling; all tracked upstream source files are
verified without rewriting timestamps on unchanged preparation. The upstream
algorithm/model/thresholds are not patched. CPU inference uses one worker and the
upstream eight model threads: request eight CPUs, not one CPU per worker.

The [official Cactus route](https://github.com/songbowang125/Swave/tree/v1.6)
uses the GFA, raw `vg deconstruct` VCF, reference FASTA and assembly TSV. The pilot
uses the manifest's **matched GREF CLIP GFA/raw-VCF pair**, never biological CLIP
DNA with a different graph's node IDs or a normalized VCF with stale AT indexes.
GREF adds synthetic reference paths; its original-reference chromosome copy is
the bounded target here, not its `_alt` reference fragments. See
[Cactus GREF documentation](https://github.com/ComparativeGenomicsToolkit/cactus/blob/master/doc/pangenome.md).

Two cases run:

1. **Known answers:** deterministic engineered allele paths with insertion,
   deletion, inversion, tandem duplication, inverted duplication and a deletion
   plus inversion. A single-SNP negative control is not an SV. An explicitly
   missing genotype tests missingness. This is caller-only truth, not a benchmark
   of graph construction or nonhuman population sensitivity.
2. **Bounded production inputs:** at most 24 eligible top-level raw sites wholly
   within `chr1_1:1000000–2000000` (zero-based half-open), selected by seeded
   SHA-256 ranks. Alleles are capped at 50kb and 16 alleles per site. These limits
   control pilot cost, not biological priority. Eligibility/exclusion counts,
   original raw sites, path traversals and genotype adaptations are retained.

When the adjacent raw-VCF tabix index is available, region preparation uses
PySAM0.22.1's native indexed fetch and retains original record text; otherwise
it records a sequential fallback. Indexed and sequential adapters are tested to
produce byte-identical selected source records and genotype projections.

The real-input adapter validates the identity ledger, observed graph phases,
allele indexes, raw AT-node DNA and REF sequence against the exact source FASTA.
Only observed phases are passed to Swave. A padded unobserved phase may be dropped
only if missing. Nonuniform unphased genotypes are masked rather than arbitrarily
phased. GT is explicitly extracted from FORMAT; other fields remain in the source
ledger. Native Swave graph-column aliases are not silently combined into biological
individuals. Forward-boundary sites match native Swave's Cactus eligibility;
duplicate source snarl IDs follow its first-record policy and are counted.

Only required graph-node DNA is materialized for the native caller. This is an
**allele-node bundle**, not a reconstructed regional graph. A complete unchanged
reference chromosome is retained for native flanking-sequence lookup; chromosome
coordinates are not shifted. Reference/node FASTA indexes are created inside the
calling task so they cannot modify earlier prepared outputs or invalidate resume.

## Evidence and limits

Keep original native multiallelic and split path-VCFs, stdout/stderr, caller log,
runtime/model/version metadata, source records/AT, identity/GT mapping, event and
genotype tables, and R/ggplot2 figures. Source and native coordinates remain
separate. Native path REF/ALT are **not** ordinary DNA VCF alleles. No custom event
classifier or new quality cutoff is substituted for Swave. Child-process errors
are checked as well as exit status and required output files.

The known-answer results recover all six engineered event/component classes and
emit no split SV for the SNP control, preserving masked-sample missingness.
Native length estimates are 991bp for engineered 1000bp INS/DEL/DUP, 1981bp for
the 2000bp inversion, and 971bp for the 1000bp inverted duplication. Boundaries
differ by tens of bp; class agreement is **not exact-breakpoint validation**.

The reference input column is reported missing by the tested native caller even
when its input GT is zero. Native AC/AN/AF/NS are retained but not promoted into
whole-cohort biological allele frequencies. Native PASS/MediumQual/LowQual are
the caller's own sequence-consistency labels, not independent truth/read support.
Do not infer biological absence from skipped/unreported sites. Interchromosomal
event linkage, nested/whole-chromosome rearrangements, read validation and
exhaustive genotype/novelty claims remain unassessed.

Runtime is pinned in `environments/swave_pilot.yml`: upstream Python3.7.9,
PyTorch1.10.1 CPU, NumPy1.21.6, with PySAM0.21.0 and headless OpenCV4.5.5.64.
The PySAM version differs from upstream's legacy 0.15.3; native FASTA/VCF APIs,
fixtures and identity/missingness checks are exercised explicitly. Matplotlib is
an upstream runtime dependency; pipeline report figures use pinned R4.3.3,
ggplot2 3.5.2 and readr2.1.5. Packages are declared in environments, not installed
dynamically by analysis tasks.

Local checks use native Linux paths without whitespace (an upstream TSV parser
limitation). On the local Ubuntu26 host, loading the legacy CPU PyTorch library
needed its ELF executable-stack flag cleared with patchelf0.19.3; weights and
upstream Python source were unchanged. This host-only runtime compatibility step
is not silently applied to CREST or to graph evidence. Local Java17 validation
invokes the Nextflow23.10.1 application/dependencies directly to avoid the old
Capsule launcher's incompatibility with the newer local JVM. CREST uses its
existing Nextflow23.10.1 module.

The exact declared environment was independently built and used for the final
six-task native/cache test. Detailed local evidence and remaining adoption gates
are in the [local acceptance assessment](../planning_docs/swave-pilot-local-2026-12-04.md).

## Validation and CREST handoff

`tests/run_swave_pilot_checks.sh` runs genotype boundary tests and six actual
Nextflow tasks (two input preparations, two native calls, two reports), followed
by unchanged resume. It checks seven known-answer outcomes, missingness, the real
adapter on engineered inputs, source/input immutability and report links. The
declared biological GREF-region CREST acceptance is now complete; larger and
full-cohort resource use remains unassessed.

Sync the repository, then run from the CREST project root:

```bash
mkdir -p comparisons/swave-pilot-01
sbatch --parsable --partition=normal --job-name=swave_pilot \
    --time=1-00:00:00 --nodes=1 --cpus-per-task=1 \
    --output=comparisons/swave-pilot-01/slurm-%j.out \
    gcl_genome_assembly/scripts/comparisons/run_swave_pilot.sh \
    "$PWD/genome_assembly" 373251 "$PWD/comparisons/swave-pilot-01"
```

Preparation verifies large source hashes and downloads only the pinned Swave
source/model bundle. Initial input hashing/environment creation may take time
before analysis tasks appear. Provisional task allowances: 8GB/8h for bounded
input preparation, 8 CPUs/16GB/4h for each serialized native call, and 4GB/1h for
R reporting. These are allowances, not measured genome-wide runtime predictions.
No GPU, whole-genome realignment or new read-database count is requested.

Reports:
`comparisons/swave-pilot-01/results/known/report/swave_pilot_report.md` and
`comparisons/swave-pilot-01/results/real/report/swave_pilot_report.md`.
Return `comparisons/swave-pilot-01.review.tar.gz`, created automatically after
the unchanged six-task cache check. Known-answer disagreements are retained as
`REVIEW_KNOWN_ANSWER_DISAGREEMENT`, not silently passed or hidden. On failure the
launcher creates `comparisons/swave-pilot-01.debug.tar.gz` with relevant task
scripts, logs and input metadata. Keep work/cache for diagnosis and resume.

Review real-site allele identity, supported classes, native missingness/quality,
coordinate precision and resources before deciding production scope. Then wire
accepted consumers and revisit the combined pangenome report as agreed.
