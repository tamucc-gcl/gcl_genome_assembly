#!/usr/bin/env bash
set -euo pipefail
[[ $# -eq 4 ]] || { echo 'Usage: run_graph_qc_extensions.sh PRODUCTION_OUTPUT ACCEPTED_QC_RESULTS TAXID PILOT_OUTPUT' >&2; exit 2; }
source=$(realpath "$1")
baseline=$(realpath "$2")
taxid=$3
[[ "$taxid" =~ ^[0-9]+$ ]] || { echo 'TAXID must be numeric' >&2; exit 2; }
mkdir -p "$4"
run=$(realpath "$4")
if [[ -n "${GCL_PIPELINE_DIR:-}" ]]; then
    pipeline=$GCL_PIPELINE_DIR
elif [[ -n "${SLURM_SUBMIT_DIR:-}" ]]; then
    pipeline="$SLURM_SUBMIT_DIR/gcl_genome_assembly"
    [[ -f "$pipeline/main.nf" ]] || pipeline="$SLURM_SUBMIT_DIR"
else
    pipeline=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
fi
pipeline=$(realpath "$pipeline")
test -f "$pipeline/scripts/comparisons/graph_qc_extensions.nf"
module load nextflow/23.10.1 miniconda3
mkdir -p "$run/launch" "$run/inputs/sharing"
for name in denominators.json haplotype.hist.tsv individual.hist.tsv haplotype.growth.tsv individual.growth.tsv haplotype.groups.tsv individual.groups.tsv; do
    cp "$source/pangenome/$taxid/sharing/$name" "$run/inputs/sharing/"
done
cp "$source/pangenome/$taxid/pangenome_identity.tsv" "$run/inputs/"
cp "$baseline/pangenome/$taxid/qc/graph_qc_provenance.tsv" "$run/inputs/accepted_graph_identity.tsv"
printf 'source\tbaseline_qc\ttaxid\n%s\t%s\t%s\n' "$source" "$baseline" "$taxid" > "$run/inputs/source.tsv"
printf 'path\tsha256\n' > "$run/inputs/pipeline_sha256.tsv"
for name in nextflow.config scripts/comparisons/graph_qc_extensions.nf modules/pangenome_qc_extensions.nf \
    py_scripts/pangenome_variability.py py_scripts/pangenome_qc_evidence.py py_scripts/pangenome_sharing.py \
    py_scripts/pangenome_growth_fit.py py_scripts/pangenome_source_audit.py r_scripts/pangenome_qc_extensions.R; do
    digest=$(sha256sum "$pipeline/$name" | cut -d' ' -f1)
    printf '%s\t%s\n' "$name" "$digest" >> "$run/inputs/pipeline_sha256.tsv"
done
cp "${BASH_SOURCE[0]}" "$run/inputs/launcher.sh"
cd "$run/launch"
nextflow -log "$run/nextflow-${SLURM_JOB_ID:-local}.log" -c "$pipeline/nextflow.config" \
    run "$pipeline/scripts/comparisons/graph_qc_extensions.nf" -profile slurm -w "$run/work" -resume \
    --source "$source" --baseline_qc "$baseline" --taxid "$taxid" --outdir "$run/results"
tar --dereference -czf "$run.review.tar.gz" --exclude='degree_nodes.tsv.gz' -C "$run" results inputs \
    "nextflow-${SLURM_JOB_ID:-local}.log"
printf '\nReview archive: %s.review.tar.gz\n' "$run"
