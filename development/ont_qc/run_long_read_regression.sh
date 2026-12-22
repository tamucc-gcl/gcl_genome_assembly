#!/bin/bash
#SBATCH --job-name=hifi_regress
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=04:00:00
#SBATCH --output=comparisons/long-read-regression-01/slurm-%j.out
set -eo pipefail
module load nextflow/23.10.1 miniconda3
set -u
cd "$SLURM_SUBMIT_DIR"
pipeline="$PWD/gcl_genome_assembly"
dev="$pipeline/development/ont_qc"
cd comparisons/long-read-regression-01
mkdir -p results/pipeline
export NXF_ANSI_LOG=false NXF_OPTS="-Xms512m -Xmx4g"
git -C "$pipeline" rev-parse HEAD > revision.txt
rc=0
nextflow -log "$PWD/nextflow-$SLURM_JOB_ID.log" \
  -c "$pipeline/nextflow.config" -c "$dev/long_read_regression.config" \
  run "$dev/long_read_regression.nf" -profile slurm -resume -w "$PWD/work" \
  --outdir "$PWD/results" --jellyfish_hash_size 2M --hifiasm_bloom_filter_bits 0 || rc=$?
if (( rc == 0 )); then
    python3 -B "$dev/check_long_reads.py" synthetic 2>&1 | tee check.txt || rc=$?
else
    echo "Nextflow failed ($rc)" > check.txt
fi
shopt -s nullglob
files=(revision.txt check.txt nextflow-"$SLURM_JOB_ID".log slurm-"$SLURM_JOB_ID".out)
for item in results/pipeline/pipeline_trace.txt results/depth.tsv results/assembly/contig/hifiasm/*.log results/assembly/contig/purge_dups/*.purge_summary.tsv; do
    if [[ -f "$item" ]]; then files+=("$item"); fi
done
tar -czhf ../long-read-regression-01.review.tar.gz "${files[@]}"
exit "$rc"
