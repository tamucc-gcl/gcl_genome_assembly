# Private/accessory evidence pilot

Delivery order: private/accessory evidence, then Swave/SV pilot, then final combined report review. The accepted bounded measurements now have a [production consumer and combined run](pangenome-integration.md). The old automatic-verdict prototype remains uncalled.

The accepted Panacus membership counts describe graph sharing, not validated biological novelty. This pilot measures whether graph-private/accessory windows are recovered in full cohort assemblies and supported by constituent k-mers in full individual HiFi reads. It applies no novelty, repeat or removal verdicts. No gene presence/absence analysis is implied.

## Bounded selection

Use the audited biological **CLIP** GFA, explicit assembly/individual identity ledger and accepted Panacus bp histograms. Reconcile all haplotype/individual histogram bins before selecting anything. Carriers are distinct assemblies/individuals, regardless of repeated path visits or orientation. Sparse node IDs are supported without max-ID arrays. Current pilot limit: 64 observed haplotypes.

For the explicit focal individual, select at most **50 windows per assembly per candidate class**, using reproducible seeded hash ranks:

| Class | Graph membership |
|---|---|
| Haplotype-private | One observed haplotype carrier |
| Individual-private across multiple haplotypes | Multiple haplotype carriers, all from one individual |
| Shared accessory | More than one, fewer than all observed individual carriers |
| Core control | All observed individuals represented; both haplotypes not required |

Each window is 1,000 bp from a nonoverlapping grid within a maximal run of one class. Short runs and leftover run ends are unassessed. The quota/window length constrain pilot cost and are not biological cutoffs. One-to-one controls require the same assembly, source sequence and length; missing controls remain explicit. With two focal haplotypes, there are at most 300 candidate windows plus 300 controls. Selected path occurrences and distinct graph bp have different denominators.

Coordinates are 0-based half-open traversal offsets within an exact GFA path record, **not original assembly FASTA coordinates**. Preserve the path name, record hash, orientation-correct query DNA and sequence hash. FULL-only/clipped-out sequence is not sampled. Observed haplotype availability is recorded; a single observed haplotype cannot establish diploid absence.

## Native evidence

- Minimap2 **2.31**, separately against every audited full assembly, including the source and sister haplotype. `asm20 -c --eqx --secondary=yes -N 50`; single-part index per target. Exact =/X/I/D operations give paired/matching query-base unions within each target, best single-record matching fraction/identity and available MAPQ. No reported alignment is not proof of absence; low-complexity self windows can also be unreported. Union matching can combine loci. Full native PAFs and logs are retained. [Minimap2 manual](https://lh3.github.io/minimap2/minimap2.html).
- Meryl **1.4.2**, canonical query k-mers, default k=21. Reuse successful retained `BUILD_MERYL_DB` tasks only when their raw canonical count command, k, index and full current individual HiFi read source can be verified. An unavailable/incompatible database is **not assessed**; no expensive full-read counting is started automatically. Stream `intersect READ_DB QUERY_DB` and print the small intersection, retaining counts from the first/read input. Native packed-base strand ordering is normalized for comparison, without changing counts. [Meryl reference](https://github.com/marbl/meryl/blob/master/documentation/source/reference.rst).
- Per window/read individual: valid ACGT positions, distinct canonical mers, fraction detected and zero-inclusive read multiplicity summaries. N-containing positions do not enter the denominator. Constituent k-mers are unphased and do not establish locus identity or adjacency; repeats can produce cross-individual support. Core controls expose non-detection sensitivity. No ad hoc single-copy normalization or control-percentile verdicts.

Evidence generation is separate from the R/ggplot2 presentation. Plot dependencies are pinned (R4.3.3, ggplot2 3.5.2, readr2.1.5); tasks do not install packages dynamically. Tables retain every window/target comparison, including unreported alignments. Plot faceting separates self, sister haplotype and other-individual evidence.

PAF accounting follows Minimap2 2.31's native ambiguity rules: full edit-script
columns equal PAF block length plus the `nn` ambiguous-column count. The native
`--eqx` script can encode N/N as `=`, so matching-query support excludes
non-ACGT query bases before reconciling with native residue matches. Paired-query
span still measures aligned positions; best-record identity uses matches divided
by full edit-script columns, including ambiguous columns. Coordinates, native
match counts and the block-length/`nn` relationship remain strict checks. Native
regression cases cover query/target ambiguity, N/N, gaps and reverse mappings.

## CREST run

Sync the pipeline repository first. From the project root:

```bash
mkdir -p comparisons/private-evidence-pilot-01
sbatch --parsable --partition=normal --job-name=private_pilot \
    --time=2-00:00:00 --nodes=1 --cpus-per-task=1 \
    --output=comparisons/private-evidence-pilot-01/slurm-%j.out \
    gcl_genome_assembly/scripts/comparisons/run_private_evidence_pilot.sh \
    "$PWD" "$PWD/genome_assembly" 373251 Sde-CTlk_104 \
    "$PWD/comparisons/private-evidence-pilot-01"
```

The acceptance launcher requires verified read databases for every cohort individual, then performs a first execution followed by an unchanged resume to verify ordinary caching. If a database cannot be verified, preparation writes availability diagnostics to `inputs/private_inputs.json` and stops before Nextflow instead of silently accepting a skipped read branch. The underlying optional workflow can still represent missing evidence explicitly. Do not remove `work`, the launch cache or retained read databases. Input hashing scans full FASTAs and the compressed full HiFi sources; it can take time before Nextflow starts. Re-running unchanged preparation keeps JSON timestamps stable.

Output: `comparisons/private-evidence-pilot-01/results/report/report/private_evidence_report.md`. Return `comparisons/private-evidence-pilot-01.review.tar.gz` (created automatically). The Slurm controller log is the requested `slurm-<jobid>.out` in that comparison directory. The archive includes all evidence, figures, scope, availability, versions, logs and both traces, excluding large full assembly/read databases and indexes.

Initial requests: one 32GB membership scan (12h allowance); at most two assembly searches concurrently (4 CPUs/24GB each); at most two streamed read-database queries (4 CPUs/16GB each). Meryl query counting is bounded to selected windows. These are provisional resource requests, **not measured full-size runtime estimates**. Local native fixtures, rendered plots and first/resume behavior are tested; full-size pilot timing/memory and database availability remain CREST acceptance gates before production wiring.

Acceptance requires carrier-bin reconciliation, all assembly targets, explicit read availability, correct controls/denominators, retained native evidence, usable figures and cached resume. Review the full-size evidence and cost before extending beyond one focal individual or adding stronger biological conclusions. Do not revive the older identity-threshold/automatic-verdict prototype.

## Current acceptance — 2026-12-04

The [complete bounded CTlk pilot passes](../planning_docs/private-evidence-pilot-01-completion-assessment.md):
597 windows, ten assembly targets, all five existing full-read databases,
5,970 assembly comparisons and 2,985 independently reconciled read comparisons.
All eighteen tasks cache on an unchanged resume. Each read-database query took
24.7–29.8s and 2.3GB RSS; new Nextflow work took about four minutes including
scheduling, excluding preflight/source hashing. No further focal-pilot run is
needed. Full production/cohort wiring remains pending; next is the Swave/SV pilot,
then the agreed final report review. This accepts measurements, not biological
novelty or an exhaustive sequence-absence test.

## Pilot 01 preparation history

The following records earlier partial runs, superseded by completion above.

[Partial acceptance, 2026-12-03](../planning_docs/private-evidence-pilot-01-assessment.md):
the full graph scan, 597 sampled/control windows, all ten assembly searches,
5,970 comparisons, rendered assembly figure and all twelve cached tasks pass.
The scan took 34m27s/4.4GB RSS; bounded assembly tasks took 28.9–33.4s and
5.4–8.7GB RSS. Full-read evidence was skipped because the checker parsed an
apostrophe in a shell comment as an unclosed quote. That parser and its
regression fixture are fixed. Sync and resubmit the **same command and output
directory** above to reuse the completed scan/searches and test the missing
read-kmer branch. Full-read evidence and its real resource use remain pending;
this is not yet production acceptance.

Follow-up 1581645 preserved all 86 retained window/assembly files and reused all
eleven scan/search tasks, but exposed a second input-checking assumption: copied
scratch inputs need not survive in retained work. The checker now uses native
Nextflow staging provenance to verify the original full HiFi input, with unit
and real Nextflow 23.10.1 scratch-copy regressions passing. The acceptance
launcher requires actual read evidence and stops early on unresolved inputs.
Resubmit in the same directory; full-read tests remain the open gate.

The subsequent strict-preflight quote error was reproduced with the real
BUILD_MERYL_DB module: its Groovy-rendered version printf contains a literal
quoted newline. Preparation now tokenizes only the intended count/staging
commands, with contextual error messages. Unit tests and a native real-module
copy-to-scratch check pass. Full-size read-kmer acceptance remains pending.
