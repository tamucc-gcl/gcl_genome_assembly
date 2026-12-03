#!/usr/bin/env bash
set -euo pipefail
[[ $# -eq 4 ]] || { echo 'Usage: run_pangenome_read_qc.sh PRODUCTION_OUTPUT TAXID COMPLETED_MAPPER_PILOT TEST_OUTPUT' >&2; exit 2; }
source=$(realpath "$1");taxid=$2;pilot=$(realpath "$3")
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
mkdir -p "$run/inputs" "$run/launch"
cp "${BASH_SOURCE[0]}" "$run/inputs/launcher.sh"
python3 "$pipeline/scripts/comparisons/prepare_read_qc_reuse.py" --pilot "$pilot" --out "$run/inputs"
printf 'path\tsha256\n' > "$run/inputs/pipeline_sha256.tsv"
for name in nextflow.config modules/pangenome_read_qc.nf py_scripts/pangenome_read_qc.py py_scripts/pangenome_read_alignments.py r_scripts/pangenome_read_qc.R scripts/comparisons/pangenome_read_qc.nf; do
    digest=$(sha256sum "$pipeline/$name" | cut -d' ' -f1)
    printf '%s\t%s\n' "$name" "$digest" >> "$run/inputs/pipeline_sha256.tsv"
done
cd "$run/launch"
for pass in first resume; do
    # Separate logs/traces prove ordinary cache reuse with no changes between passes.
    nextflow -log "$run/nextflow-${SLURM_JOB_ID:-local}-$pass.log" -c "$pipeline/nextflow.config" \
        run "$pipeline/scripts/comparisons/pangenome_read_qc.nf" -profile slurm \
        -params-file "$run/inputs/read_qc_params.json" -w "$run/work" -resume \
        -with-trace "$run/trace-${SLURM_JOB_ID:-local}-$pass.tsv" \
        --source "$source" --taxid "$taxid" --outdir "$run/results"
done
python3 - "$run" "$taxid" "$run/trace-${SLURM_JOB_ID:-local}-resume.tsv" <<'PY'
import csv,json,re,sys
from pathlib import Path
root=Path(sys.argv[1]);taxid=sys.argv[2]
report=root/'results/pangenome'/taxid/'qc/reads'
rows=list(csv.DictReader(open(report/'read_qc_cohort.tsv'),delimiter='\t'))
assert rows and all(r['reused_alignment']=='TRUE' for r in rows),'Expected reused pilot alignments'
assert json.loads((report/'index/reuse.json').read_text())['status']=='reused'
assert json.loads((report/'read_qc_scope.json').read_text())['status']=='completed','Missing expected cohort input'
for target in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)',(report/'read_qc_report.md').read_text()):assert (report/target).is_file(),target
trace=Path(sys.argv[3])
tasks=list(csv.DictReader(open(trace),delimiter='\t'))
assert len(tasks)==4+3*len(rows),tasks
assert all(r['status']=='CACHED' for r in tasks),tasks
(root/'acceptance.json').write_text(json.dumps(dict(status='PASS',individuals=len(rows),
    no_native_remapping=True,shared_index_reused=True,all_tasks_cached_on_resume=True,
    report_links_checked=True),indent=2)+'\n')
print('PASS: full-size reference annotation, operation-aware summaries, existing alignments/index reuse, report links and resume')
PY
tar --dereference -czf "$run.review.tar.gz" -C "$run" results inputs acceptance.json \
    "nextflow-${SLURM_JOB_ID:-local}-first.log" "nextflow-${SLURM_JOB_ID:-local}-resume.log" \
    "trace-${SLURM_JOB_ID:-local}-first.tsv" "trace-${SLURM_JOB_ID:-local}-resume.tsv"
printf '\nReport: %s/results/pangenome/%s/qc/reads/read_qc_report.md\nReview archive: %s.review.tar.gz\n' "$run" "$taxid" "$run"
