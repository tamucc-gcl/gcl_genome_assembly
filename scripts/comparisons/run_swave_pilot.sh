#!/usr/bin/env bash
set -euo pipefail
[[ $# -eq 3 ]] || { echo 'Usage: run_swave_pilot.sh PRODUCTION_OUTPUT TAXID TEST_OUTPUT' >&2; exit 2; }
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
export CONDA_CHANNEL_PRIORITY=flexible
mkdir -p "$run/inputs" "$run/launch"
debug_on_failure() {
    status=$?
    trap - ERR
    set +e
    python3 - "$run" <<'PY'
import shutil,sys,tarfile
from pathlib import Path
root=Path(sys.argv[1]);debug=root/'debug';debug.mkdir(exist_ok=True)
for task in (root/'work').glob('*/*'):
    if not task.is_dir():continue
    for relative in ('.command.sh','.command.run','.command.out','.command.err','prepared/scope.json','prepared/raw.selected.vcf','native/stdout.log','native/stderr.log','native/swave.log','native/native_run.json'):
        source=task/relative
        if source.is_file():
            dest=debug/task.parent.name/task.name/relative;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(source,dest)
with tarfile.open(str(root)+'.debug.tar.gz','w:gz') as out:
    for source in [root/'inputs',debug]+list(root.glob('nextflow-*.log'))+list(root.glob('trace-*.tsv')):
        if source.exists():out.add(source,arcname=str(source.relative_to(root)))
PY
    echo "Pilot failed. Diagnostic archive: $run.debug.tar.gz" >&2
    exit "$status"
}
trap debug_on_failure ERR
cp "$pipeline/scripts/comparisons/run_swave_pilot.sh" "$run/inputs/launcher.sh"
python3 "$pipeline/scripts/comparisons/prepare_swave_pilot.py" --source "$source" --taxid "$taxid" --out "$run/inputs" \
    --chromosome chr1_1 --start 1000000 --end 2000000 --limit 24
printf 'file\tsha256\n' > "$run/inputs/pipeline_sha256.tsv"
for name in environments/swave_pilot.yml scripts/comparisons/swave_pilot.py scripts/comparisons/prepare_swave_pilot.py \
    scripts/comparisons/prepare_swave_region.py scripts/comparisons/swave_pilot_report.py scripts/comparisons/swave_pilot.nf r_scripts/swave_pilot.R; do
    printf '%s\t%s\n' "$name" "$(sha256sum "$pipeline/$name" | cut -d' ' -f1)" >> "$run/inputs/pipeline_sha256.tsv"
done
cd "$run/launch"
for pass in first resume; do
    nextflow -log "$run/nextflow-${SLURM_JOB_ID:-local}-$pass.log" -c "$pipeline/nextflow.config" \
        run "$pipeline/scripts/comparisons/swave_pilot.nf" -profile slurm -resume \
        -params-file "$run/inputs/params.json" --outdir "$run/results" -w "$run/work" \
        -with-trace "$run/trace-${SLURM_JOB_ID:-local}-$pass.tsv"
done
python3 - "$run" "$run/trace-${SLURM_JOB_ID:-local}-resume.tsv" <<'PY'
import csv,json,re,sys
from pathlib import Path
root=Path(sys.argv[1])
with open(sys.argv[2]) as f:trace=list(csv.DictReader(f,delimiter='\t'))
assert len(trace)==6 and all(r['status']=='CACHED' for r in trace),'Expected six cached pilot tasks'
for kind in ('known','real'):
    report=root/'results'/kind/'report'
    for target in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)',(report/'swave_pilot_report.md').read_text()):assert (report/target).is_file(),target
known=json.loads((root/'results/known/report/assessment.json').read_text())
real=json.loads((root/'results/real/report/assessment.json').read_text())
status='PASS' if known['known_answer_cases']==known['known_answer_class_agreements']==7 else 'REVIEW_KNOWN_ANSWER_DISAGREEMENT'
(root/'acceptance.json').write_text(json.dumps(dict(status=status,all_six_tasks_cached=True,known=known,real=real,
    scope='Bounded pilot only; native class agreement is not exact-breakpoint/genotyping/population validation'),indent=2)+'\n')
PY
tar --dereference -czf "$run.review.tar.gz" -C "$run" results inputs acceptance.json \
    "nextflow-${SLURM_JOB_ID:-local}-first.log" "nextflow-${SLURM_JOB_ID:-local}-resume.log" \
    "trace-${SLURM_JOB_ID:-local}-first.tsv" "trace-${SLURM_JOB_ID:-local}-resume.tsv"
printf '\nKnown-answer report: %s/results/known/report/swave_pilot_report.md\nReal-region report: %s/results/real/report/swave_pilot_report.md\nReview archive: %s.review.tar.gz\n' "$run" "$run" "$run"
