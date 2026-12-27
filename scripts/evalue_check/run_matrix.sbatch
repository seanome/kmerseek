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
#   N_TASKS=4 sbatch --array=0-3 run_matrix.sbatch
# N_TASKS is the number of tasks the settings are shared out over. To run task 2 again, keep it:
# N_TASKS=4 sbatch --array=2 run_matrix.sbatch. Settings that finished are skipped.
# An alphabet is measured at its k-mer size in alphabets.tsv; hp_lehninger2_k19 is hp_lehninger2
# at k = 19.
# Writes ROOT/ALPHABET.OPTION/. The option "default" passes no --ka-constants.
set -euo pipefail

: "${BIN:?}" "${SHARED:?}" "${ROOT:?}" "${SCRIPTS:?}" "${ALPHABETS:?}" "${OPTIONS:?}" "${N_TASKS:?}"
export BIN SHARED DATABASES
i=0
ran=0
status=0
for alphabet in $ALPHABETS; do
    for option in $OPTIONS; do
        mine=$((i % N_TASKS))
        i=$((i + 1))
        [[ $mine == "${SLURM_ARRAY_TASK_ID:-0}" ]] || continue
        ran=$((ran + 1))
        flags="--ka-constants $option"
        [[ $option != default ]] || flags=""
        if [[ $alphabet =~ ^(.+)_k([0-9]+)$ ]]; then
            name=${BASH_REMATCH[1]} ksize=${BASH_REMATCH[2]}
        else
            name=$alphabet
            ksize=$(awk -v a="$alphabet" '$1 == a { print $2 }' "$SCRIPTS/alphabets.tsv")
        fi
        if [[ -e $ROOT/$alphabet.$option/finished ]]; then
            echo "$alphabet k=$ksize $option: already finished"
            continue
        fi
        start=$SECONDS
        # One failed setting must not lose the others of this task, but the task still fails.
        OUT=$ROOT/$alphabet.$option ALPHABET=$name KSIZE=$ksize INDEX_ARGS=$flags \
            bash "$SCRIPTS/run_checks.sbatch" || { status=1; echo "FAILED $alphabet $option"; }
        echo "$alphabet k=$ksize $option: $((SECONDS - start)) s"
    done
done
if ((ran == 0)); then
    echo "task ${SLURM_ARRAY_TASK_ID:-0} of $N_TASKS has no setting to run" >&2
    exit 1
fi
exit $status
