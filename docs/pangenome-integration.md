# Pangenome analysis and reporting

The `main.nf` pangenome workflow includes graph QC,
ODGI/MultiQC, Panacus sharing/accumulation and variability, Gretl,
component/chromosome correspondence, and sampled HiFi read-QC consumers.
Private and accessory sequence evidence, Swave and Pangrowth can be enabled
individually. The table below describes the scope of each analysis.

## Optional analyses

| Setting | Default | Scope and requirements |
|---|---|---|
| `pangenome_private_evidence` | false | Bounded windows and controls for configured focal individuals; full current cohort assemblies and available verified full-read meryl databases; requires growth/membership tables |
| `pangenome_swave` | false | All eligible top-level sites in the raw GREF VCF; matched raw GREF GFA/VCF, pinned source/model and audited assembly identities; no genome-wide frequency or breakpoint claim |
| `pangenome_pangrowth` | false | Whole biological CLIP path sequences and current accepted Panacus/Gretl scope; canonical k-mer union/core comparison |
| `pangenome_pangrowth_ks` | `21` | Comma-separated distinct values in 1..31; 31 is an explicitly slower sensitivity analysis |
| `pangenome_optional_inputs` | empty | JSON with `private` and `swave` scope records; example below |

```json
{
  "private": [{"manifest": "/project/evidence/private/private_inputs.json"}],
  "swave": [{"manifest": "/project/evidence/swave/inputs.json", "source": "/project/tools/Swave-pinned"}]
}
```

## Prepare optional inputs

Use the accepted result directory for the same species and graph. The following
examples run from the project root. Set `SOURCE` to that directory, `TAXID`
to the graph taxid and `FOCAL` to an individual in its identity ledger.
Use a separate destination for each graph and focal individual. Swave verifies
its pinned source archive and model. Use Python with tar extraction filters.

```bash
helpers="$PWD/gcl_genome_assembly/py_scripts"
inputs="$PWD/comparisons/optional-inputs/$TAXID"
python3 "$helpers/prepare_private_evidence_inputs.py" \
    --project "$PWD" --source "$SOURCE" --taxid "$TAXID" \
    --focal "$FOCAL" --out "$inputs/private/$FOCAL"
python3 "$helpers/prepare_swave_inputs.py" --whole \
    --source "$SOURCE" --taxid "$TAXID" --out "$inputs/swave"
```

For the example JSON above, set the private manifest to
`$inputs/private/$FOCAL/private_inputs.json`. For Swave, use the absolute
`swave_inputs` and `swave_source` values in `$inputs/swave/params.json` as
`manifest` and `source`. Save the combined JSON and supply its absolute path
to `--pangenome_optional_inputs`. Enable each requested branch separately.
Omit unused entries. Pangrowth needs no external manifest.

Multiple private focal individuals can share a species. Duplicate species/focal
pairs are rejected. Swave accepts one whole-graph manifest per configured
species. The workflow verifies current graph and cohort identities. Missing
full-read databases are recorded as unassessed. Use `--require-read-evidence`
on the private preparation command to require complete read evidence.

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
