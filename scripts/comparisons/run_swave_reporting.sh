#!/usr/bin/env bash
set -euo pipefail
project=$(realpath "$1")
taxid=$2
[[ "$taxid" =~ ^[0-9]+$ ]] || exit 2
pipeline="$project/gcl_genome_assembly"
prior="$project/comparisons/swave-whole-$taxid-01"
run=$(realpath -m "$project/comparisons/swave-reporting-$taxid-01")
[[ "$run" == "$project/comparisons/swave-reporting-$taxid-01" ]] || exit 2
module load nextflow/23.10.1 miniconda3
export CONDA_CHANNEL_PRIORITY=flexible PYTHONDONTWRITEBYTECODE=1
evidence="$prior/results/pangenome/$taxid/variants/swave"
prepared=
for plan in "$prior"/work/*/*/prepared/plan.json; do
    if cmp -s "$plan" "$evidence/scope.json"; then
        prepared=${plan%/plan.json}
        break
    fi
done
[[ -n "$prepared" ]] || { echo "No prepared plan matching $evidence/scope.json" >&2; exit 1; }
mkdir -p "$run/launch"
cd "$run/launch"
nextflow -log "$run/nextflow-$SLURM_JOB_ID.log" -c "$pipeline/nextflow.config" \
    run "$pipeline/scripts/comparisons/swave_reporting.nf" -profile slurm -resume \
    --evidence "$evidence" --prepared "$prepared" --outdir "$run/results" \
    -w "$run/work" -with-trace "$run/trace-$SLURM_JOB_ID.tsv"
cd "$run"
for asset in native_calls.png sv_{lengths,density,filters,compounds}.png sv_summary.md; do
    test -s "results/report/$asset"
done
tar -czf "$run.review.tar.gz" results/report "trace-$SLURM_JOB_ID.tsv" "nextflow-$SLURM_JOB_ID.log"
echo "$run.review.tar.gz"
