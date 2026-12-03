# Sampled HiFi read-to-graph QC

The production pangenome workflow now includes the selected **Giraffe** route by
default, with GraphAligner an explicit optional alternative. It maps one subset
of full-individual HiFi reads per contributing individual to the biological CLIP
GBZ, sharing compatible indexes within each species. Assembly construction,
contamination screening and graph construction settings are unchanged.

The [native selection tests](../planning_docs/read-mapper-selection-01.md) explain
the method choice and limits. This is contributing-read consistency evidence,
not an independent truth set or proof that private sequence is absent elsewhere.

## Controls

| Parameter | Default | Meaning |
| --- | --- | --- |
| `pangenome_read_qc` | `true` | Enable the branch when graph construction is enabled and not validation-only |
| `pangenome_read_qc_mapper` | `giraffe` | Explicit alternative: `graphaligner`; never an automatic fallback |
| `pangenome_read_qc_count` | `10000` | Whole reads per contributing individual |
| `pangenome_read_qc_seed` | `graph-read-qc-01` | Reproducible read-ID hash selection |
| `pangenome_read_qc_max_forks` | `2` | Concurrent mapping/import tasks across individuals and species |
| `pangenome_read_qc_cpus` | `10` | Eight alignment threads plus two reserved IO CPUs |
| `pangenome_read_qc_memory` | `80 GB` | Giraffe mapping allocation |
| `pangenome_read_qc_graphaligner_memory` | `160 GB` | Optional GraphAligner allocation |
| `pangenome_read_qc_index_cpus` | `16` | Shared native preparation CPUs |
| `pangenome_read_qc_index_memory` | `160 GB` | Shared preparation memory; target-memory hint uses 85% |
| `pangenome_read_qc_reuse` | empty | Explicit validated pilot-handoff JSON |

VG 1.76.1 and GraphAligner 1.0.20 are pinned. Giraffe uses native `hifi` mode and
long-read indexes. GraphAligner uses `-x vg --precise-clipping 0.9`; its normal
minimizer setup remains in each mapping task. Python 3.11 / NumPy 1.26.4 and
R 4.3.3 / ggplot2 3.5.2 / readr 2.1.5 / jsonlite 2.0.0 are declared before
execution. No packages are installed within an evidence or plotting task.

Full FASTQs are scanned without mapping-dependent selection: keep the lowest
SHA-256 values of `seed + NUL + read ID`, without replacement. Read order does
not change the selected FASTQ. Duplicate IDs, malformed reads, unavailable
requested counts and changed reuse fingerprints fail explicitly. Source reads
remain whole-individual data; the same individual's haplotypes do not cause
duplicate sampling. Contributors lacking HiFi input have a reasoned skip; no
Hi-C, ONT or shotgun substitution is made by this branch. Mixed cohorts can
complete partially, and a no-HiFi cohort requests no graph index or mapper work.

## Measurements and figures

Published outputs are under `pangenome/<taxid>/qc/reads/`:

- `read_qc_report.md`, linked from the species pangenome report.
- `read_qc_bases.png`: matching, substituted and not-paired fractions of all
  sampled query bases. Each query base is counted once across overlapping records.
  Native `cs` / explicit `cg` operations define pairing and matching; insertions
  and query bases outside emitted intervals stay not paired. Native GAF query
  spans and block lengths are retained without relabelling their ratio accuracy.
- `read_qc_chromosomes.png` and `read_qc_chromosome_counts.tsv`: one reference-path
  chromosome footprint per sampled read, including explicit zero counts, unknown,
  unplaced/composite, ambiguous, multiple-label and unmapped categories. This is
  a count of sampled read footprints, **not normalized chromosome read depth**.
- `read_qc_cohort.tsv`, `read_qc_status.tsv`, source scope, compressed native GAFs,
  per-read evidence, sampling fingerprints and native command/resource records.
- Index fingerprints and measured original index-preparation resources. Reused
  results are marked explicitly; their original mapping timings are not presented
  as the current import duration. Current task costs are in the Nextflow trace.

Chromosome labels are derived from reference W/P paths in an export of the exact
mapped GBZ with `vg convert -f --no-translation`. The node arrays are sorted by
native ID, not indexed by the maximum ID. Audited path aliases, all represented
assemblies, reference-walk nodes and available W spans are checked. Every GAF
target walk must use known nodes and have the correct target length. OG node IDs
are never substituted for these internal GBZ IDs.

Numbered chromosomes and explicit X/Y/W/Z names are recognized from reference-path
sequence names. Other names stay unplaced; composite names stay explicit. Nodes
shared by reference paths with different labels remain ambiguous. A read assigned
one named footprint may also traverse graph nodes absent from reference paths;
that condition is retained per read. This does not project physical read coordinates
onto source FASTA or validate private/accessory regions.

The report has Completed, Partial, Skipped, Disabled and Unavailable states rather
than treating missing inputs as negative findings. Multiple records do not imply
an assembly error. A very short alignment can have MAPQ 60; read detection and
operation-level fractions must be read together. MAPQ 255 remains unavailable.
There is no automatic biological pass/fail threshold or heuristic second pass.

## Reusing the completed full-graph pilot

Retain the pilot's `work/`, original HiFi sources and published review evidence.
The handoff checks graph identity, count, seed, individuals, native versions and
presets, original sampled FASTQs, source fingerprints and compressed GAF hashes.
It fails on mismatch rather than silently using incompatible alignments.

The following launcher reproduces the full-size integration acceptance (already
passed on 2026-12-03; do not rerun merely to reconfirm). Run from the CREST project root:

```bash
mkdir -p comparisons/read-qc-integration-01

sbatch --parsable --partition=normal --job-name=read_qc \
  --time=1-00:00:00 --nodes=1 --cpus-per-task=1 --mem=4G \
  --output=comparisons/read-qc-integration-01/slurm-%j.out \
  "$PWD/gcl_genome_assembly/scripts/comparisons/run_pangenome_read_qc.sh" \
  "$PWD/genome_assembly" 373251 \
  "$PWD/comparisons/read-mapper-pilot-01" \
  "$PWD/comparisons/read-qc-integration-01"
```

This invokes the **production read-QC module** on existing graph/read inputs.
For five eligible individuals it schedules 19 tasks: plan, shared index import,
reference annotation, five sample imports, five GAF imports, five new summaries
and one report. No native indexing, graph export or read remapping is expected
with a valid complete handoff. New work is checksum validation, same-GBZ reference
annotation, operation-aware summaries and R presentation. Index/GAF import tasks
request one CPU / 4 GB; reference annotation requests one CPU / 24 GB and retains
its numeric arrays in the Nextflow work directory. The accepted full-size annotation
took 2 min 12 s and 2.4 GB peak RSS. Indexes stay on shared storage; no new local
scratch database copy or exclusive-node allocation is introduced.

The launcher performs an immediate unchanged `-resume`, checks cached task states,
reused evidence flags and report links, then creates
`comparisons/read-qc-integration-01.review.tar.gz`. Return that archive.
The report is
`comparisons/read-qc-integration-01/results/pangenome/373251/qc/reads/read_qc_report.md`.
Logs and both traces are alongside `inputs/`, `launch/` and `work/` in that run.

For an ordinary production resume using the same imported sources, add:

```bash
-params-file "$PWD/comparisons/read-qc-integration-01/inputs/read_qc_params.json"
```

to the existing `nextflow run main.nf ... -resume` command. Keep the handoff and
original pilot while that option is configured: a rerun of an import task must
still be able to validate its original sources. Imported products are retained
as regular files (hard links where possible, copies otherwise; a private read-only
distance index), not dangling symlinks. The final production cleanup must remove
the temporary handoff option only after establishing and accepting the normal
self-contained production cache. A fresh ordinary run needs no handoff file and
generates its own indexes, subsets and mappings with the configured defaults.

## Acceptance status

Local native tests cover both mappers, exact/variant/error/repeat/split/negative
controls, edit-script sequence validation, sparse/shared/unknown GBZ nodes,
reverse query coordinates, mixed eligible/unsupported cohorts and cross-species
isolation. Both R figures and their links were inspected. The actual production
module runs and all 12 tasks in the two-species fixture resume from cache.
Pilot import was tested with native indexing and mapping commands deliberately
disabled, proving reuse of native products. Production operation parsing also
reconciles with the earlier independent audit of all 100,000 mapper/read pairs
in the real pilot. Main report collection/publication routing and renderer cases
include the new report and Partial status; graph-disabled/empty cohorts close cleanly.

**Full-size reference annotation and CREST cached integration passed** in
[read-qc-integration-01](../planning_docs/read-qc-integration-01-assessment.md):
19 successful tasks, all 19 cached on immediate resume, unchanged pilot GAFs,
independently reconciled per-read accounting/counts and 33 valid report links.
Both real figures were visually checked. No further read-QC test run is needed
now. Final combined production invocation/main-report publication acceptance
remains pending with the other graph extensions.
