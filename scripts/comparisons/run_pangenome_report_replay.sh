#!/usr/bin/env bash
#SBATCH --partition=normal
#SBATCH --job-name=pan_reports
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --output=comparisons/pangenome-reports-02/slurm-%j.out
set -euo pipefail
project=$(realpath "$SLURM_SUBMIT_DIR")
pipeline="$project/gcl_genome_assembly"
taxid=373251
parent="$project/comparisons/pangenome-reports-02"
[[ $(realpath "$parent") == "$parent" && "$SLURM_JOB_ID" =~ ^[0-9]+$ ]] || exit 2
run="$parent/$SLURM_JOB_ID"
mkdir "$run"
mkdir "$run/launch"
cd "$run/launch"
module load nextflow/23.10.1 miniconda3
export CONDA_CHANNEL_PRIORITY=flexible PYTHONDONTWRITEBYTECODE=1
prior="$project/comparisons/swave-whole-$taxid-01"
scope="$prior/results/pangenome/$taxid/variants/swave/scope.json"
prepared=
for plan in "$prior"/work/*/*/prepared/plan.json; do
    if cmp -s "$plan" "$scope"; then prepared=$(dirname "$plan"); break; fi
done
[[ -n "$prepared" ]] || { echo "No retained preparation matching $scope" >&2; exit 1; }
trace="$project/comparisons/pangenome-integration-01/trace-1583611-resume.tsv"
hash=$(awk -F '\t' '$4 ~ /MAIN_REPORTING:MAIN_REPORT / && ($5=="CACHED" || $5=="COMPLETED"){print $2}' "$trace")
[[ "$hash" =~ ^[0-9a-f]{2}/[0-9a-f]{6}$ ]] || { echo "Missing or ambiguous main report task in $trace"; exit 1; }
tasks=("$project"/work/"$hash"*)
[[ ${#tasks[@]} == 1 && -s "${tasks[0]}/.command.sh" ]] || { echo "Missing or ambiguous retained task $hash"; exit 1; }
echo "Replaying ${tasks[0]} with $prepared under $run"
for pass in first resume; do
    args=()
    if [[ "$pass" == resume ]]; then args=(-resume); fi
    nextflow -log "$run/$pass.log" -c "$pipeline/nextflow.config" run "$pipeline/scripts/comparisons/pangenome_report_replay.nf" \
        -profile slurm -w "$run/work" -with-trace "$run/$pass.tsv" "${args[@]}" \
        --outdir "$run/metadata" --replay_project "$project" --replay_taxid "$taxid" \
        --replay_task "${tasks[0]}" --replay_prepared "$prepared"
done
cd "$run"
python3 - <<'PY'
import csv,json,tarfile
from pathlib import Path
run=Path.cwd()
for name,status in [('first','COMPLETED'),('resume','CACHED')]:
    with open(name+'.tsv') as f: rows=list(csv.DictReader(f,delimiter='\t'))
    if len(rows)!=1 or rows[0]['status']!=status or rows[0]['name']!='REPLAY_REPORTS':
        raise ValueError('Unexpected '+name+' trace: '+str(rows))
    if name=='first': key=rows[0]['hash']
    elif key!=rows[0]['hash']: raise ValueError('Cached task identity differs')
result,=(run/'work').glob(key+'*/results')
validation=json.loads((result/'report_validation.json').read_text())
if validation['status']!='PASS':raise ValueError(validation)
(run/'results').symlink_to(result,target_is_directory=True)
archive=run.parent/(run.name+'.review.tar.gz')
with tarfile.open(archive,'w:gz') as bundle:
    for file in ['first.tsv','resume.tsv','first.log','resume.log']:
        bundle.add(file)
    for p in result.rglob('*'):
        if p.is_symlink() or not p.is_file():continue
        if p.suffix in ('.md','.json','.png','.tsv') and p.stat().st_size<10_000_000:
            bundle.add(p,arcname=p.relative_to(result.parent))
print('PASS',validation['checked_links'],'links and cached resume')
print('Results:',run/'results')
print('Return:',archive)
PY
