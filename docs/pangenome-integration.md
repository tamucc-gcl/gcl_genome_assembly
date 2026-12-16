# Pangenome analysis and reporting

The `main.nf` pangenome workflow includes graph QC,
ODGI/MultiQC, Panacus sharing/accumulation and variability, Gretl,
component/chromosome correspondence, and sampled HiFi read-QC consumers.
Private and accessory sequence evidence, Swave and Pangrowth can be enabled
individually. The table below describes the scope of each analysis.

## Optional analyses

| Setting | Default | Scope and requirements |
|---|---|---|
| `pangenome_private_evidence` | false | Sampled windows and matched controls for each graph contributor, all cohort assemblies and current full HiFi databases. Requires Panacus growth. |
| `pangenome_swave` | false | All eligible top-level sites in the raw GREF VCF; matched raw GREF GFA/VCF, pinned source/model and audited assembly identities; no genome-wide frequency or breakpoint claim |
| `pangenome_pangrowth` | false | Whole biological CLIP path sequences and current accepted Panacus/Gretl scope; canonical k-mer union/core comparison |
| `pangenome_pangrowth_ks` | `21` | Comma-separated distinct values in 1..31; 31 is an explicitly slower sensitivity analysis |

## Running on a new cohort

Add the following options to the normal assembly invocation to enable all three
analyses. Defaults already enable Panacus growth and Gretl for graph builds.

```bash
--run_pangenome true \
--pangenome_validate_only false \
--pangenome_pangrowth true \
--pangenome_swave true \
--pangenome_private_evidence true
```

Each eligible species uses its own graph, audited assembly identities and FASTAs
from the current invocation. No previous results directory, trace, or externally
prepared graph manifest is needed. Validation-only runs stop before analysis.
Use ordinary Nextflow `-resume` to recover matching completed tasks.

- Private evidence uses the CLIP graph and Panacus histograms. The pipeline
  shares the assembly QC meryl databases. With QC disabled it builds the
  necessary HiFi databases for graph contributors. Missing HiFi data remain
  unassessed. An individual with no eligible windows receives a scope report.
- Swave uses the matched GREF GFA and raw VCF. The raw index is optional for
  sequential reading. When at least one chromosome qualifies, one task downloads
  the pinned Swave archive from GitHub and verifies both archive and model
  checksums. Compute nodes must be able to reach the source for an uncached
  download. Chromosome tasks share that source.
- Pangrowth uses the CLIP graph, Gretl scope and Panacus tables. It can fetch
  its pinned source or use `pangenome_pangrowth_archive` for a local copy.

## Reports and dependencies

The main report includes an overview, haplotype PCoA and Swave site density
when available. Open `reports/main/pangenome_<taxid>.md` for source representation,
component correspondence, read agreement, relationships, accumulation and optional
evidence. The density counts sites with split calls per reference Mb. Multiple
allele records can originate from one site. Projection errors remain unassessed.
CLIP traversal counts visits along retained paths. A shorter path alone cannot
establish missing genomic sequence.

| Runtime source | Purpose |
| --- | --- |
| `py_scripts/swave_runtime.py` and `swave_chromosome.py` | Run the pinned caller and record chromosome-level projection issues. |
| `py_scripts/swave_report.py` | Reconcile calls, original sites and unassessed records across the graph. |
| `py_scripts/pangrowth.py` | Prepare CLIP sequences, count k-mers and compare accumulation. |
| `environments/swave.yml` and `environments/pangrowth.yaml` | Provide dependencies for each optional branch. |

Regional attribution uses `py_scripts/pangenome_regional_check.py` at runtime.
See [graph QC](graph-qc-reporting.md), [private evidence](pangenome-private-evidence.md)
and [verification](verification.md). Changing a script or an environment path
can invalidate the corresponding Nextflow cache entry.
