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
# sbatch executes a spool copy: BASH_SOURCE is not the installed script path.
if [[ -n "${GCL_PIPELINE_DIR:-}" ]]; then
    pipeline=$GCL_PIPELINE_DIR
elif [[ -n "${SLURM_SUBMIT_DIR:-}" ]]; then
    pipeline="$SLURM_SUBMIT_DIR/gcl_genome_assembly"
    [[ -f "$pipeline/main.nf" ]] || pipeline="$SLURM_SUBMIT_DIR"
else
    pipeline=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
fi
pipeline=$(realpath "$pipeline")
for name in main.nf nextflow.config scripts/comparisons/graph_qc_reporting.nf; do
    [[ -f "$pipeline/$name" ]] || { echo "Missing pipeline file: $pipeline/$name" >&2; exit 2; }
done
printf 'Pipeline directory: %s\n' "$pipeline"
module load nextflow/23.10.1 miniconda3
mkdir -p "$run/launch" "$run/inputs/sharing"
# Compact immutable snapshot of existing evidence for review; no graph copies.
for name in denominators.json sharing_summary.tsv haplotype.hist.tsv individual.hist.tsv haplotype.growth.tsv individual.growth.tsv haplotype.groups.tsv individual.groups.tsv; do
    cp "$source/pangenome/$taxid/sharing/$name" "$run/inputs/sharing/"
done
mkdir -p "$run/results/pangenome/$taxid/sharing"
cp "$run/inputs/sharing/"* "$run/results/pangenome/$taxid/sharing/"
revision='unavailable: Git metadata not supplied'
: > "$run/inputs/pipeline.patch"
if git -C "$pipeline" rev-parse --is-inside-work-tree >/dev/null 2>&1; then
    revision=$(git -C "$pipeline" rev-parse HEAD)
    git -C "$pipeline" diff --binary > "$run/inputs/pipeline.patch"
fi
printf 'source\ttaxid\tpipeline_revision\n%s\t%s\t%s\n' "$source" "$taxid" "$revision" > "$run/inputs/source.tsv"
# Fingerprint the actual runtime files even in a synced checkout without .git.
printf 'path\tsha256\n' > "$run/inputs/pipeline_sha256.tsv"
for name in nextflow.config scripts/comparisons/graph_qc_reporting.nf \
    modules/pangenome_qc_reporting.nf modules/pangenome_growth_fit.nf \
    modules/pangenome_sharing_plots.nf py_scripts/pangenome_qc_report.py \
    py_scripts/pangenome_growth_fit.py py_scripts/pangenome_sharing.py \
    r_scripts/pangenome_sharing_plots.R; do
    digest=$(sha256sum "$pipeline/$name" | cut -d' ' -f1)
    printf '%s\t%s\n' "$name" "$digest" >> "$run/inputs/pipeline_sha256.tsv"
done
cp "${BASH_SOURCE[0]}" "$run/inputs/launcher.sh"
cd "$run/launch"
nextflow -log "$run/nextflow-${SLURM_JOB_ID:-local}.log" -c "$pipeline/nextflow.config" \
    run "$pipeline/scripts/comparisons/graph_qc_reporting.nf" -profile slurm \
    -w "$run/work" -resume --source "$source" --taxid "$taxid" --outdir "$run/results"
tar --dereference -czf "$run.review.tar.gz" -C "$run" results inputs \
    "nextflow-${SLURM_JOB_ID:-local}.log"
printf '\nReview archive: %s.review.tar.gz\n' "$run"
