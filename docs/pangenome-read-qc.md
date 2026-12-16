# Sampled HiFi read-to-graph QC

The production pangenome workflow now includes the selected **Giraffe** route by
default, with GraphAligner an explicit optional alternative. It maps one subset
of full-individual HiFi reads per contributing individual to the biological CLIP
GBZ, sharing compatible indexes within each species. Assembly construction,
contamination screening and graph construction settings are unchanged.

Contributing reads measure consistency with the graph. They cannot establish
that private sequence is absent elsewhere.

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
| `pangenome_read_qc_reuse` | empty | Explicit validated handoff JSON |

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

## Reusing evidence

Leave `pangenome_read_qc_reuse` empty for fresh mapping. An explicit handoff
requires the original inputs and matching evidence. Preserve the original work
directories when importing existing mappings. Use ordinary Nextflow resume for
repeat runs with unchanged inputs.
