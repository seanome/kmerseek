#!/bin/bash
#SBATCH --job-name=evalue-fit-from
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=%x_%j.log
# The fitted settings of PR 198's run_combined.sbatch, with --ka-fit-from added and nothing
# else changed: three --pr-same-from rules, each without and with --seg-mask.
#   ROOT=<evalue_check folder> BIN=<kmerseek> OUT=<new folder> ALPHABET=polarity4 KSIZE=12 \
#       sbatch run_fit_from.sbatch
# FIT_FROM is seed (one full matching k-mer) unless given. SEED_NAME is the value that BIN takes
# for it: the test build of December 2026 needs SEED_NAME=one-kmer. FIT_FROM=none leaves the
# option out, for a binary without it. DATABASES, RULES and MASKS (plain, masked) can be given to run fewer.
set -euo pipefail
: "${ROOT:?}" "${BIN:?}" "${OUT:?}" "${ALPHABET:?}" "${KSIZE:?}"
runs=$OUT
export ALPHABET KSIZE BIN SHARED=$ROOT/shared DATABASES="${DATABASES:-ecoli ecoli.random_db}"
fit_from=${FIT_FROM:-seed}
[[ $fit_from != seed ]] || fit_from=${SEED_NAME:-seed}
from=" --ka-fit-from $fit_from"
[[ ${FIT_FROM:-} != none ]] || from=""
# Two-letter alphabets use up to 5000 calibration sequences, as in run_combined.sbatch.
fit=""
((KSIZE < 18)) || fit=" --ka-queries 5000 --ka-reference-shuffles 5"
masks=${MASKS:-plain masked}
for rule in ${RULES:-region-length-scaled region-scaled region-database}; do
    common="--pr-same-from $rule --ka-constants fitted --ka-area score-length$fit$from"
    if [[ $masks == *plain* ]]; then
        OUT=$runs/$ALPHABET.$rule.fitted.plain INDEX_ARGS=$common SEARCH_ARGS="" \
            bash "$SHARED/scripts/run_checks.sbatch"
    fi
    [[ $masks == *masked* ]] || continue
    # The index keeps its fit at give-up margin 9, so the search at 8 fits with the mask.
    OUT=$runs/$ALPHABET.$rule.fitted.masked INDEX_ARGS="$common --extend-xdrop 9" \
        SEARCH_ARGS="--extend-mismatch-penalty 2 --extend-xdrop 8 --pr-same-from $rule --ka-constants fitted --seg-mask$fit$from" \
        bash "$SHARED/scripts/run_checks.sbatch"
done
