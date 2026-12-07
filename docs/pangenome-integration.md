# Combined pangenome integration and report acceptance

The normal `main.nf` pangenome workflow includes the accepted graph-QC,
ODGI/MultiQC, Panacus sharing/accumulation and variability, Gretl,
component/chromosome correspondence, and sampled HiFi read-QC consumers.
The accepted private/accessory, Swave and Pangrowth methods now have optional
production consumers too. Their native commands and evidence calculations are
preserved; their presence in a report does not extend their validated scope.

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
  "private": [{"manifest": "/project/evidence/private/inputs.json"}],
  "swave": [{"manifest": "/project/evidence/swave/inputs.json", "source": "/project/tools/Swave-pinned"}]
}
```

Use the existing preparation helpers to produce the verified manifests. Private
manifests can list different focal individuals within a species; duplicate
species/focal pairs are refused. Swave currently accepts one whole_graph manifest per species. Configured species must have an active current graph.
Current graph/cohort mismatches fail rather than silently importing stale pilot
evidence. Missing private read databases are recorded as unassessed; production
does not automatically build full-read databases. The combined acceptance
launcher requires all cohort read databases before submitting new searches.

Runtime Swave and Pangrowth Python code is now under `py_scripts/`; the old
pilot paths are compatibility entry points. Production consumers do not call
diagnostic Nextflow entries or use test fixtures. R presentation remains
separate from native evidence. Optional branches use ordinary Nextflow caching.

## Whole-graph Swave comparison

From the project root, use a separate comparison session with the existing graph as read-only input.

```bash
mkdir -p comparisons/swave-whole-373251-01
sbatch --parsable --partition=normal --job-name=swave_all --time=4-00:00:00 --nodes=1 --cpus-per-task=1 \
  --output=comparisons/swave-whole-373251-01/slurm-%j.out \
  gcl_genome_assembly/scripts/comparisons/run_swave_whole.sh "$PWD" 373251
```

The launcher uses prepare_swave_pilot.py --whole. Regional manifests are rejected by
the production module. One preparation task scans the raw VCF and collects the
allele nodes from the GFA. Up to eight chromosome jobs run concurrently, each
requesting eight CPUs and passing that allocation to Swave. Counts in
eligibility.tsv account for every raw record, including chromosomes without eligible
sites. The review archive contains summaries. Full native records remain under
comparisons/swave-whole-373251-01/results. Resource requirements for the full
cohort still need measurement.

The separate run_pangenome_integration.sh launcher now starts an isolated session
and work directory beneath comparisons. It can recompute the entire pipeline.
Use the focused launcher above for Swave acceptance.

Detailed optional outputs:

- `pangenome/<taxid>/private/private_evidence_report.md` links every focal report,
  every selected window/control, native assembly/read evidence and availability.
- `pangenome/<taxid>/variants/swave/swave_pilot_report.md` includes native calls,
  unique event/genotype keys and all selected source-site outcomes.
- `pangenome/<taxid>/pangrowth/report/pilot_report.md` compares canonical k-mer
  curves with graph-bp curves without equating their units.
