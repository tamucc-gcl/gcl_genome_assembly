#!/usr/bin/env bash
set -euo pipefail
[[ $# -eq 4 ]] || { echo 'Usage: run_pangenome_integration.sh PROJECT PRODUCTION_OUTPUT TAXID TEST_OUTPUT' >&2; exit 2; }
project=$(realpath "$1");source=$(realpath "$2");taxid=$3
run=$(realpath -m "$4")
[[ "$run" == "$project/comparisons/"* && "$run" != "$source" && "$run" != "$source/"* ]] || { echo 'Use an isolated comparisons directory' >&2; exit 2; }
mkdir -p "$run/launch"
pipeline="${GCL_PIPELINE_DIR:-$project/gcl_genome_assembly}"
[[ -f "$pipeline/main.nf" ]] || { echo "Missing pipeline: $pipeline" >&2; exit 2; }
module load nextflow/23.10.1 miniconda3
export CONDA_CHANNEL_PRIORITY=flexible
# Never overlap controllers using the comparison launch session.
mkdir -p "$run/launch"
exec 9>"$run/launch/pangenome-integration.lock"
flock -n 9 || { echo 'Another combined integration controller holds this lock' >&2; exit 2; }
if [[ -f "$run/launch/.nextflow.pid" ]] && kill -0 "$(cat "$run/launch/.nextflow.pid")" 2>/dev/null; then
    echo 'An existing comparison Nextflow controller is active; let it finish first' >&2; exit 2
fi
python3 "$pipeline/scripts/comparisons/prepare_pangenome_integration.py" \
    --project "$project" --source "$source" --taxid "$taxid" --out "$run/inputs"
cp "$pipeline/scripts/comparisons/run_pangenome_integration.sh" "$run/inputs/launcher.sh"
cd "$run/launch"
for pass in first resume; do
    nextflow -log "$run/nextflow-${SLURM_JOB_ID:-local}-$pass.log" \
        run "$pipeline/main.nf" -profile slurm -resume -w "$run/work" \
        -params-file "$run/inputs/params.json" \
        -with-trace "$run/trace-${SLURM_JOB_ID:-local}-$pass.tsv"
done
source="$run/results"
python3 "$pipeline/py_scripts/validate_report.py" --root "$source" | tee "$run/report-validation.txt"
python3 - "$run" "${SLURM_JOB_ID:-local}" <<'PY'
import csv,json,sys
from pathlib import Path
run=Path(sys.argv[1]);job=sys.argv[2]
with (run/f'trace-{job}-resume.tsv').open() as handle:rows=list(csv.DictReader(handle,delimiter='\t'))
consumers=[r for r in rows if any(x in r['name'] for x in ('PANGENOME_PRIVATE_EVIDENCE:','PANGENOME_SWAVE:','PANGENOME_PANGROWTH:'))]
bad=[r for r in consumers if r['status'] not in ('CACHED','STORED')]
if not consumers or bad:raise ValueError('Optional consumer resume is incomplete or executed tasks: '+str([(r['name'],r['status']) for r in bad]))
new_native=[r for r in rows if r['status']=='COMPLETED' and any(x in r['name'] for x in (':HIFIASM',':CACTUS_PANGENOME',':FCS_GX_SCREEN',':PSMC_RUN'))]
if new_native:raise ValueError('Unexpected native work on unchanged resume: '+str([r['name'] for r in new_native]))
(run/'acceptance.json').write_text(json.dumps(dict(status='PASS',cached_optional_consumer_tasks=len(consumers),
    resume_status_counts={state:sum(r['status']==state for r in rows) for state in sorted({r['status'] for r in rows})},
    scope=json.loads((run/'inputs/scope.json').read_text())),indent=2)+'\n')
PY
# Include every linked graph report/figure and evidence table, omit multi-GB graph/alignments.
python3 - "$source" "$run" <<'PY'
import sys,tarfile
from pathlib import Path
source,run=map(Path,sys.argv[1:])
allowed={'.md','.json','.tsv','.csv','.yaml','.yml','.png','.svg','.html','.log','.txt'}
with tarfile.open(str(run)+'.review.tar.gz','w:gz',dereference=True) as out:
    for path in sorted((source/'pangenome').rglob('*')):
        if path.is_file() and path.suffix in allowed:out.add(path,arcname=str(Path('results')/path.relative_to(source)))
    for name in ['reports/main','assembly_report.md','pipeline/pipeline_trace.txt']:
        path=source/name
        if path.exists():out.add(path,arcname='results/'+name)
    for path in sorted(run.iterdir()):
        if path.name=='inputs' or path.suffix in ('.log','.out','.tsv','.json','.txt'):out.add(path,arcname=path.name)
PY
printf '\nMain pangenome report: %s/reports/main/pangenome_%s.md\nReview archive: %s.review.tar.gz\n' "$source" "$taxid" "$run"
