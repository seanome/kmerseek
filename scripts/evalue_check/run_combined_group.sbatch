#!/bin/bash
#SBATCH --job-name=evalue-combined-group
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=%x_%A_%a.log
# For alphabets that take minutes per setting: one array task runs every line of LIST for one
# alphabet, one after the other, with run_combined.sbatch. A setting whose folder exists is
# skipped. GROUPS_FILE has one alphabet per line.
#   ROOT=<evalue_check folder> RUNS=<folder> LIST=<file> GROUPS_FILE=<file> \
#       sbatch --array=1-N run_combined_group.sbatch
set -euo pipefail
: "${ROOT:?}" "${LIST:?}" "${GROUPS_FILE:?}"
alphabet=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$GROUPS_FILE")
failed=0
for line in $(awk -v a="$alphabet" '$1 == a {print NR}' "$LIST"); do
    read -r _ _ rule constants < <(sed -n "${line}p" "$LIST")
    [[ -e $ROOT/${RUNS:-combined}/ecoli/$alphabet.$rule.$constants.plain ]] && continue
    SLURM_ARRAY_TASK_ID=$line bash "$ROOT/logs/run_combined.sbatch" || { echo "failed: line $line"; failed=1; }
done
exit $failed
