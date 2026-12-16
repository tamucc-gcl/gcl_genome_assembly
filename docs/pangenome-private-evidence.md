# Private and accessory sequence evidence

See [optional input preparation](pangenome-integration.md#prepare-optional-inputs).

The accepted Panacus membership counts describe graph sharing, not validated biological novelty. This analysis measures whether graph-private/accessory windows are recovered in full cohort assemblies and supported by constituent k-mers in full individual HiFi reads. It applies no novelty, repeat or removal verdicts. No gene presence/absence analysis is implied.

## Bounded selection

Use the audited biological **CLIP** GFA, explicit assembly/individual identity ledger and accepted Panacus bp histograms. Reconcile all haplotype/individual histogram bins before selecting anything. Carriers are distinct assemblies/individuals, regardless of repeated path visits or orientation. Sparse node IDs are supported without max-ID arrays. The implementation supports up to 64 observed haplotypes.

For the explicit focal individual, select at most **50 windows per assembly per candidate class**, using reproducible seeded hash ranks:

| Class | Graph membership |
|---|---|
| Haplotype-private | One observed haplotype carrier |
| Individual-private across multiple haplotypes | Multiple haplotype carriers, all from one individual |
| Shared accessory | More than one, fewer than all observed individual carriers |
| Core control | All observed individuals represented; both haplotypes not required |

Each window is 1,000 bp from a nonoverlapping grid within a maximal run of one class. Short runs and leftover run ends are unassessed. The quota/window length constrain computational cost and are not biological cutoffs. One-to-one controls require the same assembly, source sequence and length; missing controls remain explicit. With two focal haplotypes, there are at most 300 candidate windows plus 300 controls. Selected path occurrences and distinct graph bp have different denominators.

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
