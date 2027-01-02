#!/bin/bash
#SBATCH --job-name=evalue-combined-group
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=%x_%A_%a.log
# For alphabets that take minutes per setting: one array task runs every line of LIST for one
# alphabet, one after the other, with run_combined.sbatch. MASKS picks the plain run, the masked run
# or both, as there. A run is skipped when its last file is there. If its folder exists without that
# file, the job names the folder and exits 1: another job may still be writing it. GROUPS_FILE has
# one alphabet per line, or an alphabet and a k-mer size; KSIZE in RUNS is explained in
# run_combined.sbatch.
#   ROOT=<evalue_check folder> RUNS=<folder> LIST=<file> GROUPS_FILE=<file> \
#       sbatch --array=1-N run_combined_group.sbatch
set -euo pipefail
: "${ROOT:?}" "${LIST:?}" "${GROUPS_FILE:?}"
read -r alphabet ksize < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$GROUPS_FILE") || true
RUNS=${RUNS:-combined}
MASKS=${MASKS:-plain masked}
failed=0
for line in $(awk -v a="$alphabet" -v k="$ksize" '$1 == a && (k == "" || $2 == k) {print NR}' "$LIST"); do
    read -r _ k rule constants < <(sed -n "${line}p" "$LIST")
    base=$ROOT/${RUNS/KSIZE/$k}/ecoli/$alphabet.$rule.$constants
    missing=""
    for mask in $MASKS; do
        out=$base.$mask
        gzip -t "$out/ecoli.sub8.random.on.ecoli.random_db.hits.csv.gz" 2> /dev/null && continue
        if [[ -e $out ]]; then
            echo "not finished: $out; if no job is writing it, delete it and rerun"
            failed=1
        else
            missing="$missing${missing:+ }$mask"
        fi
    done
    [[ -n $missing ]] || continue
    SLURM_ARRAY_TASK_ID=$line MASKS=$missing bash "$ROOT/logs/run_combined.sbatch" || { echo "failed: line $line"; failed=1; }
done
exit $failed
