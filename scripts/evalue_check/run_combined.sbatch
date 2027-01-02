#!/bin/bash
#SBATCH --job-name=evalue-combined
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=03:00:00
#SBATCH --output=%x_%A_%a.log
# One line of LIST per array task: ALPHABET KSIZE RULE CONSTANTS. Runs run_checks.sbatch on
# E. coli with the repaired count of places, without and then with --seg-mask.
#   ROOT=<evalue_check folder> LIST=<file> sbatch --array=1-N run_combined.sbatch
# RUNS names the output folder in ROOT; the default is "combined".
# MASKS (default "plain masked") picks one of the two runs, so that each can be its own job.
# DATABASES and SPECIES (the folder inside RUNS) default to E. coli; submit_ecoli_yeast.sh sets both.
# The word KSIZE in RUNS becomes the k-mer size, to keep several sizes of one alphabet apart.
set -euo pipefail
: "${ROOT:?}" "${LIST:?}"
read -r ALPHABET KSIZE rule constants _ < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
export ALPHABET KSIZE SHARED=$ROOT/shared BIN=$ROOT/shared/bin/${NAME:-kmerseek.combined2}
export DATABASES=${DATABASES:-ecoli ecoli.random_db}
RUNS=${RUNS:-combined}
MASKS=${MASKS:-plain masked}
[[ $MASKS =~ ^(plain|masked|plain\ masked)$ ]] || { echo "MASKS: plain, masked or both, not $MASKS" >&2; exit 1; }
out=$ROOT/${RUNS/KSIZE/$KSIZE}/${SPECIES:-ecoli}
mkdir -p "$out"
# At k = 29, 200 calibration sequences share too few k-mers to fit K. All two-letter sizes
# (18 and up) use up to 5000, so that they can be compared.
fit=""
((KSIZE < 18)) || fit=" --ka-queries 5000 --ka-reference-shuffles 5"
common="--pr-same-from $rule --ka-constants $constants --ka-area score-length$fit"
if [[ $MASKS == *plain* ]]; then
    OUT=$out/$ALPHABET.$rule.$constants.plain INDEX_ARGS=$common SEARCH_ARGS="" \
        bash "$SHARED/scripts/run_checks.sbatch"
fi
[[ $MASKS == *masked* ]] || exit 0
# A stored fit is made without the mask. For a fitted line the index keeps its fit at give-up
# margin 9, so the search at 8 makes its own, with the mask and the same count of places. A
# closed form comes from the composition, so the stored one is used.
extra=""
[[ $constants == fitted ]] && extra=" --extend-xdrop 9"
OUT=$out/$ALPHABET.$rule.$constants.masked INDEX_ARGS="$common$extra" \
    SEARCH_ARGS="--extend-mismatch-penalty 2 --extend-xdrop 8 --pr-same-from $rule --ka-constants $constants --seg-mask$fit" \
    bash "$SHARED/scripts/run_checks.sbatch"
