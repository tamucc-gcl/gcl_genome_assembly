# Verifying a run

## Inputs and isolation

Review [the interface](core-interface.md) and select a separate launch directory,
work directory and output tree for comparisons. Keep raw data, accepted reviews
and production results read-only. The following example assumes a project root
with the pipeline checkout and input tables in sibling directories.

```bash
project="$PWD"
pipeline="$project/gcl_genome_assembly"
run="$project/comparisons/input-check"
mkdir -p "$run"
cd "$run" || exit 1
nextflow run "$pipeline/main.nf" -entry VALIDATE_INPUTS -profile slurm \
    -w "$run/work" --outdir "$run/results" \
    --sample_sheet "$project/data/assembly_samplesheet.csv" \
    --hic_readsets "$project/data/hic_readsets.csv"
```

Omit the Hi-C option when unavailable. Input validation cannot test native
assemblers, the contents of the final reports or optional graph calculations.

## Full workflow

1. Use a separate comparison directory for the main run. Record the exact
   revision, inputs, settings and versions. Confirm the trace includes the
   requested stages and the expected sample and haplotype identities.
2. Check source fingerprints and coordinates before reusing reviewed cuts.
   Inspect the contig and final FCS reports separately. Confirm the requested
   Hi-C QC stages, organelle outputs and any enabled PSMC fits.
3. For eligible species, reconcile the graph ledger with the assemblies, review
   source representation and check the mapping sample sizes. Check [optional
   analyses](pangenome-integration.md#optional-analyses) on a fresh launch and
   confirm that each species uses the correct contributors and current graph.
4. Review the rendered figures and retained tables. Check counts, units,
   coordinate labels and missing evidence. Inspect the main and species reports
   and run the published-link validator with `run` pointing to the full run.

```bash
python3 "$pipeline/py_scripts/validate_report.py" --root "$run/results"
```

The validator checks published targets. A pass cannot establish that the
underlying scientific measurements are correct.

## Resume

Repeat the unchanged invocation with `-resume` in the same launch directory
using the same work path. Save both traces. Confirm expected tasks are present
and cached or stored, and investigate repeated expensive tasks. A changed
command, staged source, environment path, parameter or input may trigger a
fresh task. Keep work directories for publications using symbolic links.
