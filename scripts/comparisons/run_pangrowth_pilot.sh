#!/usr/bin/env bash
set -euo pipefail
[[ $# -eq 4 ]] || { echo 'Usage: run_pangrowth_pilot.sh PRODUCTION_OUTPUT GRETL_FULL_RESULTS TAXID PILOT_OUTPUT' >&2; exit 2; }
source=$(realpath "$1");gretl=$(realpath "$2");taxid=$3
[[ "$taxid" =~ ^[0-9]+$ ]] || exit 2
mkdir -p "$4";run=$(realpath "$4")
if [[ -n "${GCL_PIPELINE_DIR:-}" ]]; then pipeline=$GCL_PIPELINE_DIR
elif [[ -n "${SLURM_SUBMIT_DIR:-}" ]]; then
    pipeline="$SLURM_SUBMIT_DIR/gcl_genome_assembly"
    [[ -f "$pipeline/main.nf" ]] || pipeline="$SLURM_SUBMIT_DIR"
else pipeline=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
fi
pipeline=$(realpath "$pipeline")
module load nextflow/23.10.1 miniconda3
mkdir -p "$run/launch" "$run/inputs"
cp "${BASH_SOURCE[0]}" "$run/inputs/launcher.sh"
printf 'source\tgretl_results\ttaxid\n%s\t%s\t%s\n' "$source" "$gretl" "$taxid" > "$run/inputs/source.tsv"
printf 'path\tsha256\n' > "$run/inputs/pipeline_sha256.tsv"
for name in nextflow.config scripts/comparisons/pangrowth_pilot.nf scripts/comparisons/pangrowth_pilot.py scripts/comparisons/pangrowth_pilot.R environments/pangrowth-pilot.yaml; do
    digest=$(sha256sum "$pipeline/$name" | cut -d' ' -f1)
    printf '%s\t%s\n' "$name" "$digest" >> "$run/inputs/pipeline_sha256.tsv"
done
cd "$run/launch"
nextflow -log "$run/nextflow-${SLURM_JOB_ID:-local}.log" -c "$pipeline/nextflow.config" \
    run "$pipeline/scripts/comparisons/pangrowth_pilot.nf" -profile slurm -w "$run/work" -resume \
    --source "$source" --gretl_results "$gretl" --taxid "$taxid" --outdir "$run/results"
tar --dereference -czf "$run.review.tar.gz" -C "$run" results inputs "nextflow-${SLURM_JOB_ID:-local}.log"
printf '\nReview archive: %s.review.tar.gz\n' "$run"
