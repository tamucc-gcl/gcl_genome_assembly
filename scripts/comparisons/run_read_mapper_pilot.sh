#!/usr/bin/env bash
set -euo pipefail
[[ $# -ge 3 && $# -le 5 ]] || { echo 'Usage: run_read_mapper_pilot.sh PRODUCTION_OUTPUT TAXID PILOT_OUTPUT [READS_PER_INDIVIDUAL=10000] [SAMPLES=all]' >&2; exit 2; }
source=$(realpath "$1");taxid=$2
[[ "$taxid" =~ ^[0-9]+$ ]] || exit 2
mkdir -p "$3";run=$(realpath "$3")
if [[ -n "${GCL_PIPELINE_DIR:-}" ]]; then pipeline=$GCL_PIPELINE_DIR
elif [[ -n "${SLURM_SUBMIT_DIR:-}" ]]; then
    pipeline="$SLURM_SUBMIT_DIR/gcl_genome_assembly"
    [[ -f "$pipeline/main.nf" ]] || pipeline="$SLURM_SUBMIT_DIR"
else pipeline=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
fi
pipeline=$(realpath "$pipeline")
module load nextflow/23.10.1 miniconda3
mkdir -p "$run/inputs" "$run/launch"
cp "${BASH_SOURCE[0]}" "$run/inputs/launcher.sh"
options=();[[ -z "${5:-}" ]] || options+=(--samples "$5")
[[ -z "${MAPPER_READS_DIR:-}" ]] || options+=(--reads-dir "$MAPPER_READS_DIR")
python3 "$pipeline/scripts/comparisons/read_mapper_pilot.py" configure \
    --source "$source" --taxid "$taxid" --out "$run/inputs" --count "${4:-10000}" "${options[@]}"
cp "$source/pangenome/$taxid/pangenome_identity.tsv" "$source/pangenome/$taxid/pangenome_manifest.tsv" "$run/inputs/"
printf 'path\tsha256\n' > "$run/inputs/pipeline_sha256.tsv"
for name in nextflow.config scripts/comparisons/read_mapper_pilot.nf scripts/comparisons/read_mapper_pilot.py r_scripts/read_mapper_pilot.R; do
    digest=$(sha256sum "$pipeline/$name" | cut -d' ' -f1)
    printf '%s\t%s\n' "$name" "$digest" >> "$run/inputs/pipeline_sha256.tsv"
done
cd "$run/launch"
nextflow -log "$run/nextflow-${SLURM_JOB_ID:-local}.log" -c "$pipeline/nextflow.config" \
    run "$pipeline/scripts/comparisons/read_mapper_pilot.nf" -profile slurm -w "$run/work" -resume \
    -with-trace "$run/trace-${SLURM_JOB_ID:-local}.tsv" \
    --inputs "$run/inputs" --outdir "$run/results"
tar --dereference -czf "$run.review.tar.gz" -C "$run" results inputs \
    "trace-${SLURM_JOB_ID:-local}.tsv" "nextflow-${SLURM_JOB_ID:-local}.log"
printf '\nReport: %s/results/mapper_pilot/mapper_report.md\nReview archive: %s.review.tar.gz\n' "$run" "$run"
