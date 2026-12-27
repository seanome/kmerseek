#!/bin/bash
#SBATCH --job-name=evalue-combined-group
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=%x_%A_%a.log
# For alphabets that take minutes per setting: one array task runs every line of LIST for one
# alphabet, one after the other, with run_combined.sbatch. A setting whose folder exists is
# skipped. GROUPS_FILE has one alphabet per line, or an
# alphabet and a k-mer size; KSIZE in RUNS is explained in run_combined.sbatch.
#   ROOT=<evalue_check folder> RUNS=<folder> LIST=<file> GROUPS_FILE=<file> \
#       sbatch --array=1-N run_combined_group.sbatch
set -euo pipefail
: "${ROOT:?}" "${LIST:?}" "${GROUPS_FILE:?}"
read -r alphabet ksize < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$GROUPS_FILE") || true
RUNS=${RUNS:-combined}
failed=0
for line in $(awk -v a="$alphabet" -v k="$ksize" '$1 == a && (k == "" || $2 == k) {print NR}' "$LIST"); do
    read -r _ k rule constants < <(sed -n "${line}p" "$LIST")
    [[ -e $ROOT/${RUNS/KSIZE/$k}/ecoli/$alphabet.$rule.$constants.plain ]] && continue
    SLURM_ARRAY_TASK_ID=$line bash "$ROOT/logs/run_combined.sbatch" || { echo "failed: line $line"; failed=1; }
done
exit $failed
