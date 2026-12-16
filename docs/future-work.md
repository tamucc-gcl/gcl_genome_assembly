# Future assembly pipeline work

Use this page to keep proposals and recoverable source references between major
releases. For each addition record the question, expected benefit, available
evidence, unresolved risks, next experiment and decision date.

## Inversions and rearrangements

**16 December 2026 — archived for the next major revision.** These nine files
are outside the active workflow. They produce candidate evidence. They have
no role in assembly edits, current SV counts or decisions about sample quality.

### What could this add?

Swave evaluates eligible top-level sites in the raw GREF variant set. Two
questions remain worth testing. Can we recognize reversed sequence similarity
when the two alleles traverse different nodes? Can we see rearrangements that
span several sites by following the orientation and order of longer path blocks?

| Archived source | Purpose |
|---|---|
| `modules/pangenome_inversion_rescue.nf` | Run allele comparisons and retain candidate, interval, summary and unresolved tables. |
| `py_scripts/rescue_inversions.py` | Compare REF and ALT sequence with minimap2 on both strands. Reversed homology may be obscured by a replacement allele. |
| `modules/pangenome_stepindex.nf` | Index ODGI path steps for efficient queries against the corresponding optimized graph. |
| `modules/pangenome_untangle.nf` | Project query paths onto reference paths as oriented blocks with ODGI. |
| `modules/pangenome_rearrange.nf` | Keep projections and candidate tables paired with the correct graph and reference. |
| `py_scripts/rearrange_from_untangle.py` | Summarize path orientation, candidate inversions and repeated projections that may indicate duplications. |
| `modules/pangenome_rearrange_plots.nf` | Collect candidate tables and record which diagnostic figures were produced. |
| `r_scripts/pangenome_rearrange_plots.R` | Plot candidate counts, inverted span by chromosome, duplication sizes and orientation flags. |
| `r_scripts/sv_pilot_diagnostics.R` | Separate pairwise comparison using alignment coordinates and SyRI output. Plot alignment context, event sizes and candidate detail for cross-checking. |

### Before integration

1. Reconcile graph names, haplotypes, coordinate systems and raw VCF site IDs
   with the current identity ledger. Recover any old classifier interfaces from
   history for comparison only. Keep the pairwise diagnostics independent.
2. Test known inversions, forward replacements, repeats, duplications, entire
   reversed sequences, fragmented chromosomes and ambiguous projections.
   Compare forward and reverse covered bases on the same denominator. Merge
   overlaps without counting gaps between blocks as covered.
3. Compare candidate boundaries across projection resolutions, sister haplotypes
   and pairwise alignments. Examine spanning reads and possible assembly joins.
   Distinguish orientation choices and multiple mappings from local events.
4. Link overlapping Swave and candidate evidence by source coordinates and
   avoid double counting. Report ambiguous and unassessed loci separately.
   Measure additional supported events, false positives, runtime and memory.
5. Decide whether the gain warrants an optional workflow. Require reproducible
   runs and a cached repeat. Keep evidence separate from R/ggplot2 rendering
   and inspect the actual figures before release.

### Recover the sources

The local snapshot is `comparisons/renovation-20261216/inversions-rearrangements.zip`.
The same sources can be recovered from Git even after that directory is cleared.
Run this from the repository root with the commit available locally. Extract in
a comparison directory to avoid overwriting active sources.

```bash
mkdir -p comparisons
git archive --format=zip --output=comparisons/inversions-rearrangements.zip \
  bb10b60c3ab4b358514bdd6be31d62ececf94ac0 \
  modules/pangenome_inversion_rescue.nf \
  modules/pangenome_rearrange.nf \
  modules/pangenome_rearrange_plots.nf \
  modules/pangenome_stepindex.nf \
  modules/pangenome_untangle.nf \
  py_scripts/rearrange_from_untangle.py \
  py_scripts/rescue_inversions.py \
  r_scripts/pangenome_rearrange_plots.R \
  r_scripts/sv_pilot_diagnostics.R
```
