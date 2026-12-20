# Plant organelle annotation comparison

Run `plant_annotation.nf` separately from the assembly workflow, with the pipeline config, the Slurm profile, a dedicated comparison directory and `-resume`. This workflow leaves nuclear assemblies and existing organelle results untouched.

## Inputs

- `--pmat_result` points to the directory containing `gfa_result/PMAT_{pt,mt}.fa` and the corresponding `PMAT_{pt,mt}_main.gfa` files.
- `--org_source` contains `sampling.json`, `go_embplant_pt` and `go_embplant_mt` from the original partition and GetOrganelle run. Each graph directory must contain one selected GFA.
- `--org_validation` points to the original reserved ONT FASTQ gzip file. Read and base totals must match the manifest. The caller must supply the partition from the same run.
- `--org_sample`, `--org_species` and `--plastid_accession` supply the ID, scientific name and versioned plastid GenBank reference. Use an accession with curated genes.
- `--outdir` is the comparison results directory. The tool downloads need Internet access on compute nodes. PGA2 uses the pinned Perl script and BLAST+. PMGA uses its distributed Linux environment and a host Singularity or Apptainer runtime. Optional `--pga_assets` and `--pmga_root` can point to complete previously downloaded task outputs.

## Interpretation

The reconstruction targets one specific PMAT2 export pattern. Each organelle must have one closed path, with zero-overlap links and a sequence that matches the opposite sign of each header segment in order. If the pattern changes the workflow stops. The alternate sequence is a hypothesis. The export follows the recorded graph links. Both sequences are preserved in `evidence/paths`.

Each alternative is mapped separately with both organelles together, using two rotations. Each test requires one continuous alignment across all adjoining repeated segments plus 500 bp of single-copy sequence on either side. An exact 31-mer in each flank must be unique among those two candidate organelles, counting reverse complements. Uniqueness across the nuclear genome is untested. The table counts distinct read IDs per window. Multiple junctions can share one window. A lack of qualifying long reads may reflect read lengths. An alignment supports a local adjacency and cannot establish the physical form of a complete chromosome.

GetOrganelle alignment differences are individual alignment events, including alternate matches to repeats. This comparison does not call variants or edit sequences. The annotation jobs always use the header candidates, even when read support is ambiguous. Review the support table and coding warnings before accepting either sequence. The GenBank records preserve the annotated bases, and the derived GFF3 represents feature parts with shared IDs. The normalized files are for review and have not been prepared for database submission.

Open `organelle/report.md`. The annotated records, coding checks and maps are beside it. The original tool outputs used for annotation are under `native/`. The existing circular plotter uses its plant layout only when explicitly requested with `--organelle`.
