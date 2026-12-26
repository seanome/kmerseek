#!/bin/bash
#SBATCH --job-name=evalue-combined
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=03:00:00
#SBATCH --output=%x_%A_%a.log
# One line of LIST per array task: ALPHABET KSIZE RULE CONSTANTS. Runs run_checks.sbatch on
# E. coli with the repaired count of places, without and then with --seg-mask.
#   ROOT=<evalue_check folder> LIST=<file> sbatch --array=1-N combined.sbatch
set -euo pipefail
: "${ROOT:?}" "${LIST:?}"
read -r ALPHABET KSIZE rule constants < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
export ALPHABET KSIZE SHARED=$ROOT/shared BIN=$ROOT/shared/bin/${NAME:-kmerseek.combined2}
export DATABASES="ecoli ecoli.random_db"
out=$ROOT/combined/ecoli
mkdir -p "$out"
common="--pr-same-from $rule --ka-constants $constants --ka-area score-length"
OUT=$out/$ALPHABET.$rule.$constants.plain INDEX_ARGS=$common SEARCH_ARGS="" \
    bash "$SHARED/scripts/run_checks.sbatch"
# A stored fit is made without the mask. For a fitted line the index keeps its fit at give-up
# margin 9, so the search at 8 makes its own, with the mask and the same count of places. A
# closed form comes from the composition, so the stored one is used.
extra=""
[[ $constants == fitted ]] && extra=" --extend-xdrop 9"
OUT=$out/$ALPHABET.$rule.$constants.masked INDEX_ARGS="$common$extra" \
    SEARCH_ARGS="--extend-mismatch-penalty 2 --extend-xdrop 8 --pr-same-from $rule --ka-constants $constants --seg-mask" \
    bash "$SHARED/scripts/run_checks.sbatch"
