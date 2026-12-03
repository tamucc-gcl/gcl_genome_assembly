#!/usr/bin/env bash
set -euo pipefail
[[ $# -eq 5 ]] || { echo 'Usage: run_private_evidence_pilot.sh PROJECT PRODUCTION_OUTPUT TAXID FOCAL_INDIVIDUAL OUTPUT' >&2; exit 2; }
project=$(realpath "$1");source=$(realpath "$2");taxid=$3;focal=$4
[[ "$taxid" =~ ^[0-9]+$ ]] || exit 2
mkdir -p "$5";run=$(realpath "$5");pipeline="$project/gcl_genome_assembly"
module load nextflow/23.10.1 miniconda3
mkdir -p "$run/inputs" "$run/launch"
python3 "$pipeline/scripts/comparisons/prepare_private_evidence_pilot.py" --project "$project" --source "$source" \
    --taxid "$taxid" --focal "$focal" --out "$run/inputs" --require-read-evidence
cp "$pipeline/scripts/comparisons/run_private_evidence_pilot.sh" "$run/inputs/launcher.sh"
printf 'file\tsha256\n' > "$run/inputs/pipeline_sha256.tsv"
for relative in scripts/comparisons/private_evidence_pilot.nf scripts/comparisons/prepare_private_evidence_pilot.py \
    py_scripts/pangenome_private_candidates.py py_scripts/pangenome_private_evidence.py py_scripts/pangenome_private_report.py \
    py_scripts/pangenome_sharing.py py_scripts/pangenome_read_alignments.py r_scripts/pangenome_private_evidence.R; do
    printf '%s\t%s\n' "$relative" "$(sha256sum "$pipeline/$relative" | cut -d' ' -f1)" >> "$run/inputs/pipeline_sha256.tsv"
done
cd "$run/launch"
for pass in first resume; do
    nextflow -log "$run/nextflow-${SLURM_JOB_ID:-local}-$pass.log" -c "$pipeline/nextflow.config" \
        run "$pipeline/scripts/comparisons/private_evidence_pilot.nf" -profile slurm -resume \
        -params-file "$run/inputs/private_params.json" -w "$run/work" --outdir "$run/results" \
        -with-trace "$run/trace-${SLURM_JOB_ID:-local}-$pass.tsv"
done
python3 - "$run" "$run/trace-${SLURM_JOB_ID:-local}-resume.tsv" <<'PY'
import csv,json,re,sys
from pathlib import Path
root=Path(sys.argv[1]);report=root/'results/report/report'
with open(sys.argv[2]) as f:tasks=list(csv.DictReader(f,delimiter='\t'))
assert tasks and all(r['status']=='CACHED' for r in tasks),'Resume did not reuse every native task'
scope=json.loads((report/'private_scope.json').read_text())
assert scope['panacus_histograms']=='PASS'
manifest=json.loads((root/'inputs/private_inputs.json').read_text())
assert all(r['status']=='available' for r in manifest['reads']),'Incomplete read-database availability'
with open(report/'read_kmer_evidence.tsv') as f:read_rows=list(csv.DictReader(f,delimiter='\t'))
assert len(read_rows)==scope['sampled_windows']*len(manifest['reads']),'Incomplete full-read evidence matrix'
for target in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)',(report/'private_evidence_report.md').read_text()):assert (report/target).is_file(),target
(root/'acceptance.json').write_text(json.dumps(dict(status='PASS',tasks=len(tasks),all_cached_on_resume=True,
    graph_membership_reconciled=True,sampled_windows=scope['sampled_windows'],read_individuals=len(manifest['reads']),
    read_comparisons=len(read_rows),full_size_benchmark_pending_review=True),indent=2)+'\n')
PY
tar --dereference -czf "$run.review.tar.gz" -C "$run" results inputs acceptance.json \
    "nextflow-${SLURM_JOB_ID:-local}-first.log" "nextflow-${SLURM_JOB_ID:-local}-resume.log" \
    "trace-${SLURM_JOB_ID:-local}-first.tsv" "trace-${SLURM_JOB_ID:-local}-resume.tsv"
printf '\nReport: %s/results/report/report/private_evidence_report.md\nReview archive: %s.review.tar.gz\n' "$run" "$run"
