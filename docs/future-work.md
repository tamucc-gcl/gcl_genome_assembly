# Future assembly pipeline work

Use this page to keep proposals and recoverable source references between major
releases. For each addition record the question, expected benefit, available
evidence, unresolved risks, next experiment and decision date.

## Oxford Nanopore long reads

**17 December 2026 — scope agreed.** The first target is an unpolished
primary nuclear assembly from one diploid individual without Hi-C. Use
hifiasm in ONT mode for compatible reads. Same-individual shotgun Illumina
reads can supply genome-size estimates and independent k-mer QC. Keep
assembly, mapping and k-mer input choices separate so ONT alone also works.

For diploid long-read samples, plan for one primary assembly without Hi-C
and two assemblies with Hi-C when phasing is supported. Preserve the
per-sample `n_hap` override and distinguish partially phased output from
Hi-C phasing. The primary-only test cannot validate the following extensions.
Record a decision and date for each after reviewing its evidence.

### Hi-C scaffolding and chimera review

- **Phasing and scaffolding.** Preserve library and read-set identities through
  the existing Hi-C interface. Test a real ONT and Hi-C sample in both
  two-output and primary-only modes. Check hifiasm graph identities, YaHS
  joins, contact maps and coordinate changes across scaffolding rounds.
  Confirm that the primary-only route uses Hi-C for scaffolding without
  claiming Hi-C phasing.
- **Chimera evidence.** Compare known joins and intact controls with ONT
  spanning reads, assembly alignments and independent Hi-C contacts. Measure
  how read length, alignment identity, clipping, repeats and split alignments
  affect false calls before adopting thresholds. Check retained BAM identity
  and preserve manual decisions tied to the exact assembly. Report unavailable
  evidence separately from measured zero support.
- **Finishing.** Test ONT gap filling and telomere extension separately.
  Verify each changed sequence against spanning reads and its original
  coordinates before enabling either operation by default.

### Pangenome and demographic inference

- **Pangenome.** Test an eligible cohort with multiple individuals. Check
  graph membership and representation for primary and paired assemblies.
  Benchmark ONT graph mapping and private/accessory read support against
  matched evidence. Track platform and k-mer source so differences in error
  profiles or missing reads cannot masquerade as sequence absence.
- **PSMC.** Compare callable sequence, heterozygosity and inferred histories
  from supported paired assemblies and a primary assembly with matched
  reads. Evaluate ONT and shotgun Illumina calling separately. Keep the
  existing HiFi-specific calling route restricted to its validated input.

### Polishing and plant organelles

- **Polishing.** Retain the unpolished baseline. Compare a model-matched
  ONT consensus polisher, short-read polishing and a combined treatment.
  Revisit Pilon and alternatives for short-read assemblies as well. Compare
  base errors, BUSCO, structural changes, haplotype preservation and runtime.
  Reserve independent validation reads where possible and disclose any
  overlap between polishing and evaluation data.
- **Organelle recovery.** A lower-priority pilot can compare GetOrganelle
  on matched shotgun reads with PMAT2 on ONT reads for plastids and plant
  mitochondria. Retain unresolved graphs and test read support for alternative
  paths. Review potential nuclear insertions before using organelle matches
  to remove nuclear contigs.
- **Plant organelle annotation.** After recovery is evaluated, compare
  reproducible annotation options with curated references for both organelles.
  Check gene boundaries, trans-spliced genes, duplicated regions and partial
  assemblies. Keep recovery and annotation status separate in the reports.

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
