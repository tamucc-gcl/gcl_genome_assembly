# Bounded HiFi Giraffe / GraphAligner pilot

Standalone evaluation before choosing a production read-to-graph QC method.
It consumes an existing production biological CLIP GBZ and full-individual HiFi
FASTQs. It does not rerun assembly, clipping, graph construction or contamination
searches. It is not enabled by the production pangenome workflow yet.

## Scope and native methods

- Default: 10,000 whole HiFi reads from each individual listed in the graph identity
  ledger, once per individual rather than once per haplotype. An explicit comma-separated
  contributor subset can narrow the pilot. No Hi-C substitution or invented shotgun data.
- Each FASTQ is scanned completely. Keep the reads with the smallest SHA-256 of
  `seed + NUL + read ID`, without replacement, then write in hash order. This is
  reproducible under input record reordering; duplicate IDs, malformed FASTQ and
  insufficient available reads fail. Selection does not depend on mapping success,
  read length, sequence or quality. The whole source and sampled FASTQ hashes are retained.
- Pin **vg 1.76.1**, using `autoindex --workflow lr-giraffe --gbz` and `giraffe -b hifi`.
  One index task is shared across the samples. GraphAligner **1.0.20** uses its
  variation-graph preset `-x vg` and documented HiFi `--precise-clipping 0.9` setting.
  Its normal minimizer setup belongs to each mapping task, not a fictitious separate
  reusable index. Exact native commands and versions are retained.
- Export GraphAligner's GFA directly from the same GBZ with
  `vg convert -f --no-translation`. Preserve internal numeric IDs, check the GBZ
  hash before/after indexing and refuse an unexpected substituted GBZ. No graph
  simplification or alignment filtering is introduced by the renderer.
- Both mappers receive the exact same retained FASTQ and alignment-thread count.
  Ten CPUs are allocated per mapping task: eight alignment threads plus two for
  GraphAligner's IO. At most two mapping tasks run concurrently across all samples.

These follow the [Giraffe long-read documentation](https://github.com/vgteam/vg/wiki/Mapping-long-reads-with-Giraffe)
and [GraphAligner documentation](https://github.com/maickrau/GraphAligner).
Giraffe uses haplotype-aware indexes; GraphAligner searches graph topology. Equal
graph sequence/topology does not make their search algorithms equivalent.

## Measurements and limits

The report separates shared indexing/export resources from per-sample mapping
resources. Linux `wait4` records wall time, CPU time and peak RSS of each native
command; Nextflow trace records scheduling and other task costs. GraphAligner graph
loading/seeding remains included in its mapping time. Source FASTQ scanning and
hashing are preparation costs, not charged to either mapper's mapping time.

Mapping rate counts every sampled read, including ones omitted by the mapper.
Aligned query bp use a union of all emitted query intervals per read. Identity
is native GAF matches / block length, aggregated across alignment records and
explicitly labelled as such: overlapping records can contribute twice. It is not
accuracy against a truth set. Per-read tables retain emitted record counts,
primary/secondary tags when present, untyped counts and available MAPQ. MAPQ 255
means unavailable. Multiple records do not necessarily mean alternative mappings,
and MAPQ values from the two tools are not assumed calibrated to one another.

This first run has one observation per mapper/sample, not replicated speed trials.
Filesystem caches, shared-storage contention and differing graph representations
can affect resource measurements. Do not extrapolate small-fixture runtimes to the
full graph. Indexing still consumes the whole graph even when read counts are small.

No chromosome support is inferred by borrowing ODGI node IDs. Those IDs have not
been proven equivalent to the GBZ IDs; verified translation is a separate requirement
before a regional support consumer. A sampled global QC result cannot establish
absence of private/accessory sequence. No automatic graph quality call or mapper
winner is generated.

## CREST run

Sync the updated pipeline first. Run from the project root:

```bash
mkdir -p comparisons/read-mapper-pilot-01

sbatch --parsable --partition=normal --job-name=mapper_pilot \
  --time=3-00:00:00 --nodes=1 --cpus-per-task=1 --mem=4G \
  --output=comparisons/read-mapper-pilot-01/slurm-%j.out \
  gcl_genome_assembly/scripts/comparisons/run_read_mapper_pilot.sh \
  "$PWD/genome_assembly" 373251 "$PWD/comparisons/read-mapper-pilot-01"
```

The launcher expects `genome_assembly/fastq/hifi/<individual>.fastq.gz` and
`genome_assembly/pangenome/373251/{pangenome_manifest.tsv,pangenome_identity.tsv}`.
Set `MAPPER_READS_DIR` to a relocated full-individual FASTQ directory if needed.
It verifies all requested read inputs before submitting indexing work.

Optional final arguments are read count and a comma-separated individual subset:

```bash
# Same launcher arguments, then: 10000 Sde-CTlk_104
```

With five contributors there are 17 tasks: five sampling tasks, one shared
index/export task, ten mapper tasks and one report task. Initial requests are
16 CPUs / 256 GB / 24 h for shared preparation and 10 CPUs / 192 GB / 24 h per
mapping task. These are provisional resource budgets, not runtime predictions.
Large products remain under the pilot's `work/`, on shared storage; this first
comparison does not stage another whole graph to local scratch or reserve exclusive
nodes. No automatic high-memory retry or expensive full-graph rerun is hidden.

Outputs:

- `comparisons/read-mapper-pilot-01/results/mapper_pilot/mapper_report.md`
- Figures, comparison/per-read tables, sampled/source fingerprints, native logs,
  commands and compressed GAFs alongside that report.
- `comparisons/read-mapper-pilot-01.review.tar.gz` is made automatically on success.
  Return this archive. It excludes full FASTQs, source graph and index products.
- Controller logs: `slurm-<jobid>.out` and `nextflow-<jobid>.log` in the pilot directory.
  The trace is `trace-<jobid>.tsv`.

Resubmit the same command to resume. Retain `work/` and `launch/.nextflow/` until
acceptance: these contain reusable indexes, samples, mappings and Nextflow cache.
The production assembly outputs are read-only inputs to this pilot.

## Local acceptance

Known-answer tests cover order-independent full-file sampling, duplicate/short
inputs, omitted/explicit unmapped reads, new vg GAF headers, overlapping query
intervals, secondary/untyped alignments, unavailable MAPQ and unknown read IDs.
`tests/run_mapper_checks.sh` runs both pinned native tools on a real branched GBZ
with exact, alternate-allele and unmapped reads for two individuals, renders figures
with pinned R/ggplot2, checks report links and then verifies all eight Nextflow
tasks are cached. Local native acceptance passed on 2026-12-03; production-sized
resource behaviour and mapper selection remain pending the CREST pilot.

## Full-graph pilot review

The [2026-12-03 native assessment](../planning_docs/read-mapper-pilot-01-assessment.md)
accepts all 17 full-graph tasks and independent raw-GAF reconciliation. Giraffe
took about two minutes per individual, GraphAligner about 35–36 minutes; their
coverage trade-off is documented there. The subsequent
[known-answer and paired-read selection tests](../planning_docs/read-mapper-selection-01.md)
select Giraffe for routine sampled HiFi QC, keeping GraphAligner an explicit optional
method. The [production consumer](pangenome-read-qc.md) now supplies corrected
operation-level reporting, same-GBZ reference-chromosome footprints and explicit
pilot import. Local native/cache checks pass; full-size annotation and combined
production acceptance remain open.

The original native query-span and matches/block-length columns must not be
interpreted as standardized cross-mapper base coverage or accuracy. Raw edit-script
review found differing query-span and block-length conventions. The assessment
reports query-base pairing/matching unions from `cs` / `cg` operations and records
the required reporting correction before production integration. No mapping rerun
is needed to calculate those measurements from the retained GAFs.
