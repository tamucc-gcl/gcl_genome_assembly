# Matched-scope k-mer Pangrowth pilot

This standalone pilot compares native Pangrowth accumulation with the accepted
Panacus tables. It does not change production defaults or rebuild the graph.
Decision, 2026-12-01: retain Pangrowth as an optional supplementary analysis,
disabled by default. Use 21-mers as the recommended inexpensive comparison and
31-mers as an explicit sensitivity option. The standalone pilot is accepted;
optional production integration remains planned, not yet implemented.
The next reporting revision must make graph differences interpretable and graph
quality straightforward to assess; it is not limited to changing heatmap colours.

## Scope and interpretation

- Export **all paths in the accepted full CLIP OG** with native `odgi paths -f`.
  Check its SHA-256 against the accepted full-graph Gretl `expected.json`.
- Use the audited identity ledger for both haplotypes and biological individuals.
  The special graph reference alias does not create a separate individual.
  Verify every group's traversed bp and the total path count against Gretl.
- Preserve FASTA record boundaries. An individual's file contains its haplotypes
  as separate records, with no artificial sequence joins. Non-ACGT bases break
  k-mers; lower-case bases are normalized to upper case.
- Count distinct **canonical 21-mers and 31-mers**, with one occurrence sufficient
  for presence in a biological group. These are assembly/path sequences, not raw
  reads; no read-abundance filter is applied. The two k values provide a sensitivity
  comparison, not a claim that one is universally optimal.
- Run native `pangrowth hist`, `growth` and `core`. Retain the histogram, curves,
  stderr, commands, elapsed times and child-process peak RSS. Reconcile native
  curves against their histogram's combinatorial expectation.
- Require the same memberships and full-graph union in the cached Panacus tables.
  Plot expected union and strict core for both groupings. Normalize each measurement
  by **its own** full-cohort union and retain exact native counts separately.

Distinct graph bp and distinct sequence k-mers measure different objects. Repeated
sequence can collapse into the same k-mers across graph positions, while k-mers
can cross graph-node boundaries. Do not multiply k-mer counts by k to obtain bp.
The pilot uses the graph's represented path sequences; it is not an independent
test of sequences absent from or clipped out of that graph. Fragmentation and
record boundaries can reduce observable k-mers. No new openness fit, unsampled
population extrapolation or confidence interval is introduced here.

## Pinned tools and resources

Pangrowth source commit: `ed36fa75b873d280a937280ec2421ae724b36424`.
Source archive SHA-256:
`64b43670016ddec8d3510cace053db407d0028e1299ac54d7fe3bc2cb3285ee7`.
A separate build task verifies the archive, uses the shipped Rmath implementation,
disables GGcat, and records the binary hash and resolved build packages.
`environments/pangrowth-pilot.yaml` pins the compiler/build dependencies and
glibc-compatible 2.17 sysroot. Build and count tasks share that environment.
No packages are installed dynamically during an analysis task.

ODGI 0.9.4/Python 3.11 prepare sequences. Python 3.11, R 4.3.3, ggplot2 3.5.2
and readr 2.1.5 produce the report separately from counting.

Seven Nextflow tasks:

| Task | CPUs | Memory | Time limit |
| --- | ---: | ---: | ---: |
| Pinned source build | 4 | 4 GB | 1 h |
| Full-graph export/grouping | 4 | 128 GB | 4 h |
| Four counts: two groupings × two k values | 8 each, at most four concurrent | 96 GB each; 192 GB on retry | 8 h each |
| Report and R figures | 1 | 4 GB | 1 h |

These are provisional requests, **not measured full-cohort runtimes**. The accepted
graph has about 9.42 Gbp of path traversal, represented twice across the two
groupings before compression. Large grouped FASTAs and the compiled binary stay
in this pilot's work/cache directory. The review archive contains small metadata,
native counts, build provenance and report figures. No nt database is involved.

## Run on CREST

Sync the pipeline changes, then run from the project root:

```bash
mkdir -p comparisons/pangrowth-pilot-01

sbatch --parsable --partition=normal --job-name=pangrowth \
    --time=1-00:00:00 --nodes=1 --cpus-per-task=1 \
    --output=comparisons/pangrowth-pilot-01/slurm-%j.out \
    gcl_genome_assembly/scripts/comparisons/run_pangrowth_pilot.sh \
    "$PWD/genome_assembly" \
    "$PWD/comparisons/gretl-full-qc-01/results" \
    373251 "$PWD/comparisons/pangrowth-pilot-01"
```

The launcher supports Slurm's copied job script and a synced pipeline without Git
metadata. It uses an isolated launch directory and normal `-resume` caching.
Do not run two controllers against the same pilot launch directory concurrently.

Read `comparisons/pangrowth-pilot-01/results/report/pilot_report.md`.
Return the automatically generated
`comparisons/pangrowth-pilot-01.review.tar.gz` and `slurm-<jobid>.out`.
The combined production graph report will be revised after this pilot is ready
for evaluation; the standalone Gretl report remains available meanwhile.

## Local validation

Known-answer tests compare native counts with independently enumerated canonical
sets at k=3, 5, 21 and 31, covering repeats, reverse complements, ambiguous bases,
record boundaries and individual unions. A real seven-task Nextflow fixture
builds the pinned source, spells a sparse-ID OG, runs all four production-k
counts, renders the R figure and checks report links and the original graph hash.
Its Panacus-format fixture baseline is independently enumerated over graph-node
subsets; it is not claimed to be a native Panacus run. A second launch must cache
all seven tasks. The [full-cohort CREST pilot](../planning_docs/pangrowth-pilot-01-assessment.md)
also passed: export took 15m35s/89.2 GB; 21-mer tasks took about 1.5 minutes/47 GB,
whereas 31-mer tasks took 3–3.5 hours/62–65 GB. All seven tasks succeeded without
retry. Native full-cohort resume was not included in that returned archive.
Optional production integration remains planned; these are supplementary sequence-sharing
measurements, not a graph-correctness test.

Sources: [Pangrowth source](https://github.com/gi-bielefeld/pangrowth),
[Revisiting pangenome openness with k-mers](https://peercommunityjournal.org/item/10.24072/pcjournal.415.pdf).
