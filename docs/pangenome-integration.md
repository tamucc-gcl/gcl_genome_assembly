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
| `pangenome_swave` | false | Explicit GREF reference interval and site quota; matched raw GREF GFA/VCF, pinned source/model and audited assembly identities; no genome-wide frequency or breakpoint claim |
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
species/focal pairs are refused. Swave currently accepts one explicit region
scope per species. Configured species must have an active current graph.
Current graph/cohort mismatches fail rather than silently importing stale pilot
evidence. Missing private read databases are recorded as unassessed; production
does not automatically build full-read databases. The combined acceptance
launcher requires all cohort read databases before submitting new searches.

Runtime Swave and Pangrowth Python code is now under `py_scripts/`; the old
pilot paths are compatibility entry points. Production consumers do not call
diagnostic Nextflow entries or use test fixtures. R presentation remains
separate from native evidence. Optional branches use ordinary Nextflow caching.

## One combined CREST acceptance run

Sync the repository first. Run from the project root, with no other production
controller using `.nf/assembly`:

```bash
mkdir -p comparisons/pangenome-integration-01
sbatch --parsable --partition=normal --job-name=pan_integrate \
    --time=2-00:00:00 --nodes=1 --cpus-per-task=1 \
    --output=comparisons/pangenome-integration-01/slurm-%j.out \
    gcl_genome_assembly/scripts/comparisons/run_pangenome_integration.sh \
    "$PWD" "$PWD/genome_assembly" 373251 \
    "$PWD/comparisons/pangenome-integration-01"
```

This resumes **ordinary `main.nf`**, using the original production launch session,
work directory, recorded settings, sample/Hi-C tables and reviewed chimera file.
It updates `genome_assembly`, with the main graph report at
`genome_assembly/reports/main/pangenome_373251.md` and the entry report at
`genome_assembly/assembly_report.md`. Preparation/logs/traces stay in the comparison
directory. Existing native tasks are reusable when their actual inputs and
commands are unchanged; missing cache/work cannot be reconstructed. This is not
a request to rebuild assemblies or the graph. Inspect the first trace if an
unexpected expensive upstream task is submitted.

The acceptance configuration enables all accepted consumers, all five focal
individuals for bounded private evidence, the accepted Swave chr1_1 interval
1,000,000–2,000,000 (0-based half-open, up to 24 sites), and both biological
groupings' 21-mer Pangrowth curves. It preserves the optional defaults in normal
production. The Swave preparation helper can configure another explicit interval;
larger workloads require their own resource assessment.

For five individuals/ten assemblies the new private branch is 91 tasks: five
membership/window scans, fifty bounded assembly searches, five query-kmer counts,
twenty-five retained read-database queries, five focal reports and one index.
Swave adds three tasks; 21-mer Pangrowth adds five. Existing graph/read-QC and
reporting consumers may also need their first integrated production execution.
Private assembly and read searches each allow at most two concurrent tasks.
The previous full graph membership scan took about 35 minutes per focal;
the new five-focal run repeats that scan, with 32GB per scan. Target/read queries
were roughly half a minute in the focal pilot. These measurements do not bound
queue/environment creation time or larger Swave regions. The launcher reuses the
accepted read-mapper import handoff if it still exists; otherwise the normal
sampled read-QC branch runs. Pangrowth 31-mers are omitted from this run.

The launcher performs an immediate unchanged resume, validates published report
links and requires cached optional consumer tasks before creating
`comparisons/pangenome-integration-01.review.tar.gz`. Return that archive for
full-report assessment. Keep the production session, work, manifests and any
configured import sources. A report-only revision should rerun presentation,
not evidence generation. Full-size combined acceptance remains open until this
CREST archive has been checked. Current-run report/provenance tasks can regenerate
because their run context changes; that is distinct from rerunning native evidence.

Detailed optional outputs:

- `pangenome/<taxid>/private/private_evidence_report.md` links every focal report,
  every selected window/control, native assembly/read evidence and availability.
- `pangenome/<taxid>/variants/swave/swave_pilot_report.md` includes native calls,
  unique event/genotype keys and all selected source-site outcomes.
- `pangenome/<taxid>/pangrowth/report/pilot_report.md` compares canonical k-mer
  curves with graph-bp curves without equating their units.
