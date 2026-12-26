#!/bin/bash
#SBATCH --job-name=evalue-matrix
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=evalue_check_%x_%A_%a.log
# run_checks.sbatch for several alphabets and --ka-constants options, shared out over the tasks
# of a job array:
#   BIN=<binary> SHARED=<folder made by setup.sbatch> ROOT=<folder> SCRIPTS=<this folder> \
#   ALPHABETS="protein20 sdm12" OPTIONS="fitted closed-form" DATABASES="ecoli ecoli.random_db" \
#       sbatch --array=0-3 run_matrix.sbatch
# Writes ROOT/ALPHABET.OPTION/. The option "default" passes no --ka-constants.
set -euo pipefail

: "${BIN:?}" "${SHARED:?}" "${ROOT:?}" "${SCRIPTS:?}" "${ALPHABETS:?}" "${OPTIONS:?}"
export BIN SHARED DATABASES
i=0
status=0
for alphabet in $ALPHABETS; do
    for option in $OPTIONS; do
        mine=$((i % ${SLURM_ARRAY_TASK_COUNT:-1}))
        i=$((i + 1))
        [[ $mine == "${SLURM_ARRAY_TASK_ID:-0}" ]] || continue
        flags="--ka-constants $option"
        [[ $option != default ]] || flags=""
        ksize=$(awk -v a="$alphabet" '$1 == a { print $2 }' "$SCRIPTS/alphabets.tsv")
        start=$SECONDS
        # One failed setting must not lose the others of this task, but the task still fails.
        OUT=$ROOT/$alphabet.$option ALPHABET=$alphabet KSIZE=$ksize INDEX_ARGS=$flags \
            bash "$SHARED/scripts/run_checks.sbatch" || { status=1; echo "FAILED $alphabet $option"; }
        echo "$alphabet k=$ksize $option: $((SECONDS - start)) s"
    done
done
exit $status
