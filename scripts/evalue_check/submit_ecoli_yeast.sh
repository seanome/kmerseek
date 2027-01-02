#!/bin/bash
# Submit the E. coli against yeast test: one job for each line of ecoli_yeast_settings.tsv, one for
# MMseqs2 and DIAMOND, and one that scores what finished. Run on a Sherlock login node:
#   ROOT=<evalue_check folder> bash submit_ecoli_yeast.sh          DRY=1 only prints the jobs.
# A setting whose folder exists is skipped, so the command can be run again. To repeat a setting
# that failed, move its folder away first.
set -euo pipefail
: "${ROOT:?}"
cd "$(dirname "${BASH_SOURCE[0]}")"
LIST=$(cd ../../docs/evalue_check && pwd)/ecoli_yeast_settings.tsv
BUILT_FROM=70d4774a115f57844ae7c01206bcd7bc2e0aa4d2  # olgabot/evalue-combined-test
export ROOT LIST RUNS=ecoli_yeast_min_k SPECIES=ecoli_yeast NAME=kmerseek.combined2
export DATABASES="ecoli yeast yeast.random_db"
RUN=$ROOT/$RUNS

stop() { echo "$1" >&2; exit 1; }
[[ $(cat "$ROOT/shared/bin/$NAME.commit") == "$BUILT_FROM" ]] || stop "$NAME was not built from $BUILT_FROM"
for f in run_checks.sbatch found_over_expected.py make_queries.py; do
    cmp -s "$f" "$ROOT/shared/scripts/$f" || stop "$ROOT/shared/scripts/$f differs from $PWD/$f"
done
for s in ecoli yeast; do
    [[ -s $ROOT/shared/uniprot/$s.labels.tsv ]] || stop "no $ROOT/shared/uniprot/$s.labels.tsv"
done

submit() {  # prints the job's number
    if [[ ${DRY:-0} == 1 ]]; then echo "sbatch $*" >&2; echo 0; else sbatch --parsable "$@"; fi
}
[[ ${DRY:-0} == 1 ]] || mkdir -p "$RUN/logs"
after="" n=0
while IFS=$'\t' read -r alphabet k rule constants mask gb minutes; do
    n=$((n + 1))
    folder=$RUN/$SPECIES/$alphabet.$rule.$constants.$mask
    if [[ -e $folder ]]; then echo "exists, skipped: $folder"; continue; fi
    export MASKS=$mask
    id=$(submit --array="$n" --mem="${gb}G" --time="$minutes" --job-name="ecoli-yeast-$alphabet-k$k" \
        --output="$RUN/logs/%x_%A.log" run_combined.sbatch)
    after+=":$id"
done < "$LIST"
id=$(submit --output="$RUN/logs/%x_%j.log" run_ecoli_yeast_other_tools.sbatch)
submit --dependency="afterany$after:$id" --output="$RUN/logs/%x_%j.log" run_ecoli_yeast_score.sbatch
echo "logs: $RUN/logs   results: $RUN/scores"
