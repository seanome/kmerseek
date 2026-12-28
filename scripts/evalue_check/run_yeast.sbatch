#!/bin/bash
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=%x_%j.log
# One line of yeast_settings.txt: the default fit and the fit from the seed, searched on yeast and
# scored. Submit from the folder with PR 198's scripts and these:
#   ROOT=<evalue_check folder> BIN=<kmerseek> OUT=<folder> ALPHABET= KSIZE= RULES= MASKS= \
#       sbatch run_yeast.sbatch
# SIDES can name one of the two fits, to finish a job that ran out of time. First delete or move the
# setting folders which that fit left behind: run_checks.sbatch stops at a folder that exists.
# Writes OUT/<every-score|seed>/k<K>/yeast/<setting>/ and OUT/scores/<side>_k<K>.<alphabet>.tsv.
set -euo pipefail
: "${ROOT:?}" "${BIN:?}" "${OUT:?}" "${ALPHABET:?}" "${KSIZE:?}" "${RULES:?}" "${MASKS:?}"
export ROOT BIN ALPHABET KSIZE RULES=${RULES//,/ } MASKS=${MASKS//,/ }
export DATABASES="yeast yeast.random_db"
top=$OUT
module load python/3.12.1
mkdir -p "$top/scores"
for side in ${SIDES:-every-score seed}; do
    runs=$top/$side/k$KSIZE/yeast
    FIT_FROM=$side OUT=$runs bash run_fit_from.sbatch
    settings=()
    for rule in $RULES; do
        for mask in $MASKS; do settings+=("$ALPHABET.$rule.fitted.$mask"); done
    done
    python3 at_each_score_yeast.py "$runs" "$ROOT/shared/queries" "${settings[@]}" \
        > "$top/scores/${side}_k$KSIZE.$ALPHABET.tsv"
done
echo finished both sides
