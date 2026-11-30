#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 3 ]]; then
    echo 'Usage: run_graph_qc_reporting.sh PRODUCTION_OUTPUT TAXID PILOT_OUTPUT' >&2
    exit 2
fi
source=$(realpath "$1")
taxid=$2
[[ "$taxid" =~ ^[0-9]+$ ]] || { echo 'TAXID must be numeric' >&2; exit 2; }
mkdir -p "$3"
run=$(realpath "$3")
pipeline=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
module load nextflow/23.10.1 miniconda3
mkdir -p "$run/launch" "$run/inputs/sharing"
# Compact immutable snapshot of existing evidence for review; no graph copies.
for name in denominators.json sharing_summary.tsv haplotype.hist.tsv individual.hist.tsv haplotype.growth.tsv individual.growth.tsv haplotype.groups.tsv individual.groups.tsv; do
    cp "$source/pangenome/$taxid/sharing/$name" "$run/inputs/sharing/"
done
mkdir -p "$run/results/pangenome/$taxid/sharing"
cp "$run/inputs/sharing/"* "$run/results/pangenome/$taxid/sharing/"
printf 'source\ttaxid\tpipeline_revision\n%s\t%s\t%s\n' "$source" "$taxid" "$(git -C "$pipeline" rev-parse HEAD)" > "$run/inputs/source.tsv"
git -C "$pipeline" diff --binary > "$run/inputs/pipeline.patch"
cd "$run/launch"
nextflow -log "$run/nextflow-${SLURM_JOB_ID:-local}.log" -c "$pipeline/nextflow.config" \
    run "$pipeline/scripts/comparisons/graph_qc_reporting.nf" -profile slurm \
    -w "$run/work" -resume --source "$source" --taxid "$taxid" --outdir "$run/results"
tar --dereference -czf "$run.review.tar.gz" -C "$run" results inputs \
    "nextflow-${SLURM_JOB_ID:-local}.log"
printf '\nReview archive: %s.review.tar.gz\n' "$run"
