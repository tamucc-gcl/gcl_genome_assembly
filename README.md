# gcl_genome_assembly

Nextflow DSL2 pipeline for multi-individual eukaryotic genome assembly, source-bound
manual misassembly review, assembly QC and optional core pangenome construction.

Author: Jason Selwyn · TAMUCC CORE / birdlab (GCL).

## Start here

- [Supported inputs, controls, outputs and manual cuts](docs/core-interface.md)
- [ONT assembly and read QC with optional matched shotgun reads](docs/ont-read-qc.md)
- [Configured defaults](docs/parameter-defaults.tsv)
- [Verification and resume](docs/verification.md)
- [Repository layout](docs/repository-layout.md)
- [Contamination screening, reporting and optional BlobTools searches](docs/contamination.md)
- [PSMC methods and inputs](docs/psmc.md)
- [Graph QC and growth](docs/graph-qc-reporting.md)
- [Pangenome analyses and optional inputs](docs/pangenome-integration.md)
- [Pangenome tool corrections and rationale](docs/pangenome-tool-changes.md)
- [Future work and archived sources](docs/future-work.md)

## Quick start

Use Nextflow 23.10.1, conda and the configured container runtime. The `slurm` profile
is tailored to Crest; adapt resource, scratch, cache and database paths for another site.
Per-task software requirements are declared in configuration and environment files.
Mutable image defaults are recorded in provenance; override with audited immutable
images or SIF files when reproducibility requires it.

```bash
nextflow run main.nf -profile slurm -entry VALIDATE_INPUTS \
  --sample_sheet /project/data/samples.csv --hic_readsets /project/data/hic.csv

nextflow run main.nf -profile slurm -resume \
  --sample_sheet /project/data/samples.csv --hic_readsets /project/data/hic.csv \
  -params-file /project/data/assembly-params.json --outdir /project/results
```

Omit the optional Hi-C table when unused. Taxid/species and biological settings belong
in the sample table or project parameter file. Relative read paths resolve against
that input table. Keep project data, cut sheets and run outputs outside this repository.

| Input | Assembly route | Notes |
| --- | --- | --- |
| HiFi + Hi-C | hifiasm, YaHS, refinement/finishing | Library identity retained for evidence |
| HiFi only | hifiasm, refinement/finishing | One primary assembly by default |
| ONT FASTQ.gz | hifiasm in ONT mode, unpolished | Primary by default without Hi-C. Options include a matched shotgun pair for k-mer QC, [external haplotig purging](docs/ont-read-qc.md#optional-haplotig-purging) and [plant organelle recovery with PMAT2](docs/ont-read-qc.md#plant-organelles) |
| Paired shotgun reads | SPAdes, supported conditioning | Collapsed/ploidy handling and organelle status are explicit |

To check ONT read quality and yield before assembly, run the
[standalone read workflow](docs/ont-read-qc.md#standalone-read-characterization).
The main pipeline also includes this scan by default when assembly QC is enabled.

Hi-C-only rows are explicit skips. Linked-read scaffolding and shotgun + Hi-C
scaffolding are not supported. Phased fragmented assemblies may contribute to a
species graph without serving as chromosome voters or reference candidates.

## Evidence, review and reports

For supported HiFi runs with chimera detection enabled, the first pass produces
an editable **unselected** review TSV and Markdown evidence reports. Runs with
ONT inputs skip chimera review. To make a cut on a supported assembly, copy
the TSV outside generated output, review the evidence,
provide exact original-scaffold coordinates and reviewer/reason fields, then resume
with `--chimera_break /absolute/path/reviewed.tsv`. Undetected manual cuts are allowed.
The cutter validates the source fingerprint and verifies exact sequence reconstruction;
finishing and graph inputs consume the corrected sequences. Automatic cutting is deferred.

The main report is `assembly_report.md`. It links final FASTAs/name maps, organelles,
individual-based quality tables, chromosome structure, decisions and detailed reports.
Under **Assembly plots**, select a snail plot or an available mitogenome or
plastome map to open it at full size. **Organelle results** links to the
annotated files and supporting evidence.

The combined regional evidence figure and the placement-confidence figure both remain;
per-library junction contact maps are separate. The interactive QC rankings HTML remains
available. Disabled analyses do not create empty report sections.

The **Needs attention** section groups outstanding decisions, review recommendations
and observations. Its counts refer to grouped findings. Individual entries are in
`reports/main/needs_attention.tsv` and per-assembly statuses in `reports/main/review_matrix.tsv`.
An OK cell means the configured checks returned no flag. Quality shows Review when a
configured threshold is flagged. Hi-C checks measure output availability.
Compare the underlying measurements within species
and read types. Earlier FCS recommendations and final audit findings are separate.
Off, N/A and ? indicate disabled, out of scope and unavailable checks respectively.

For the detailed report, enable `--run_post_assembly true` and keep QC and
reporting enabled. Open `assembly_details.md` for Merqury copy-number spectra
when available and telomere evidence from finalized sequences. A positive
single window counts once as unresolved. Lengths come from the FASTA index.
See [reading assembly QC](docs/ont-read-qc.md#reading-assembly-qc).

## Default and optional analyses

| Analysis | Default | How to use it |
| --- | --- | --- |
| Assembly QC and reporting | Final QC and main report on | Choose `--qc_mode none`, `final_only` or `all_stages`. Report generation has its own `--run_report` switch. |
| Contamination | Contig FCS-adaptor and GX cleanup, final audit | The final screen preserves the exact FASTA. See [FCS and optional full BlobTools evidence](docs/contamination.md). |
| Pairwise comparisons | Off | Enable `--run_post_assembly true` and keep `--run_pairwise_alignments true`. |
| Pangenome | Off | Enable `--run_pangenome true` for eligible species. Graph QC includes ODGI/MultiQC, Gretl and sampled HiFi mapping when applicable. Panacus and graph relationships are enabled by default within this branch. |
| Extra graph analyses | Off | [Private/accessory evidence, whole-graph Swave and Pangrowth](docs/pangenome-integration.md) have separate switches. Each uses current workflow outputs. |
| Demographic history | Off | Enable `--run_psmc true` for eligible diploid individuals. [PSMC](docs/psmc.md) supports paired assemblies or a single representation with full HiFi reads. |

A single assembly can be reported without a graph. The default graph minimum is
two individuals of the same species. Two haplotypes of one individual count once.
Graph source flags describe path-length differences. Review the evidence before
considering any assembly edits.

## Resume and validation

Use normal Nextflow cache handling. Preserve the launch session, work directory and
published-symlink targets. Do not expect recovery after deleting cached scientific inputs.
Select a new database snapshot directory to refresh stored databases.

```bash
python3 py_scripts/validate_report.py --root /project/results
```

See [verification](docs/verification.md) for additional checks on the scientific
outputs and cache reuse.
