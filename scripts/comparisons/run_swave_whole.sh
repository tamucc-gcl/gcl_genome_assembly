#!/usr/bin/env bash
set -euo pipefail
project=$(realpath "$1")
taxid=$2
[[ "$taxid" =~ ^[0-9]+$ ]] || exit 2
pipeline="$project/gcl_genome_assembly"
baseline="$project/genome_assembly"
run=$(realpath -m "$project/comparisons/swave-whole-$taxid-01")
[[ "$run" == "$project/comparisons/swave-whole-$taxid-01" ]] || exit 2
module load nextflow/23.10.1 miniconda3
export CONDA_CHANNEL_PRIORITY=flexible PYTHONDONTWRITEBYTECODE=1
mkdir -p "$run/launch"
cd "$run/launch"
exec 9>"$run/lock"
flock -n 9 || { echo 'Swave comparison already running' >&2; exit 2; }
python3 "$pipeline/scripts/comparisons/prepare_swave_pilot.py" --whole \
    --source "$baseline" --taxid "$taxid" --out "$run/inputs"
for pass in first resume; do
    nextflow -log "$run/nextflow-$SLURM_JOB_ID-$pass.log" -c "$pipeline/nextflow.config" \
        run "$pipeline/scripts/comparisons/swave_whole.nf" -profile slurm -resume \
        -params-file "$run/inputs/params.json" --outdir "$run/results" -w "$run/work" \
        --swave_ledger "$baseline/pangenome/$taxid/pangenome_identity.tsv" \
        -with-trace "$run/trace-$SLURM_JOB_ID-$pass.tsv"
done
cd "$run"
python3 - "trace-$SLURM_JOB_ID-resume.tsv" "$taxid" <<'PY'
import csv,sys
from pathlib import Path
with open(sys.argv[1]) as handle:
    rows=list(csv.DictReader(handle,delimiter='\t'))
if not rows or any(r['status']!='CACHED' for r in rows):
    raise SystemExit('Check resume trace for repeated tasks')
folder=Path('results/pangenome')/sys.argv[2]/'variants/swave'
for name in ['swave_pilot_report.md','native_calls.png','eligibility.tsv','type_sizes.tsv','scope.json']:
    if not (folder/name).stat().st_size:raise SystemExit('Empty output '+name)
PY
tar -czhf "$run.review.tar.gz" "trace-$SLURM_JOB_ID-"*.tsv "nextflow-$SLURM_JOB_ID-"*.log \
    "results/pangenome/$taxid/variants/swave/"{swave_pilot_report.md,native_calls.png,sv_*.png,sv_*.tsv,sv_summary.md,eligibility.tsv,alternate_coordinates.tsv,unassessed_sites.tsv,type_sizes.tsv,scope.json,native_run.json}
echo "$run.review.tar.gz"
