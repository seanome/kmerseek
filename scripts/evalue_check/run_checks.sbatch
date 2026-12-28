#!/bin/bash
#SBATCH --job-name=evalue-check
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=evalue_check_%x_%j.log
# Index four databases, search nine query sets and count chance pairs, for one kmerseek binary
# and one kmerseek setting. Submit from anywhere on Sherlock:
#   BIN=<kmerseek binary> SHARED=<folder made by setup.sbatch> OUT=<new folder> \
#   ALPHABET=hp_lehninger2 KSIZE=15 [INDEX_ARGS="--flag x"] [SEARCH_ARGS="--flag y"] \
#       sbatch run_checks.sbatch
# E. coli is the database to choose on. Set DATABASES="yeast yeast.random_db" for the one check
# on yeast after the choice is made; the default is both species.
# Refuses an OUT that holds a finished run (the file `finished`); the rest of a run that stopped
# early is written again.
# Writes into OUT: DB.fit.csv, DB.index.log, QUERIES.on.DB.log, .hits.csv.gz and .tsv
# (found over expected), and QUERIES.on.DB.classes.tsv for real queries. Beside each table is one
# read without the factor for whole raw scores: .uncorrected.tsv and .uncorrected.classes.tsv.
set -euo pipefail

: "${BIN:?}" "${SHARED:?}" "${OUT:?}" "${ALPHABET:?}" "${KSIZE:?}"
DATABASES=${DATABASES:-ecoli ecoli.random_db yeast yeast.random_db}
# Sherlock has bash 4.2, where set -u refuses a plain "${list[@]}" of an empty list.
read -ra index_args <<< "${INDEX_ARGS:-}"
read -ra search_args <<< "${SEARCH_ARGS:-}"
setting=(--alphabet "$ALPHABET" --ksize "$KSIZE")
module load python/3.12.1 gcc/14.2.0
export RAYON_NUM_THREADS=$SLURM_CPUS_PER_TASK
Q=$SHARED/queries
# A folder of its own: run_matrix.sbatch runs several settings in one job, and an index that a
# failed one left behind would stop the next.
WORK=$(mktemp -d "$L_SCRATCH_JOB/XXXXXX")
trap 'rm -rf "$WORK"' EXIT
score() { python3 "${SCRIPTS:-$SHARED/scripts}/found_over_expected.py" "$@"; }

if [[ -e $OUT/finished ]]; then echo "$OUT holds a finished run; give a new folder" >&2; exit 1; fi
mkdir -p "$OUT"
printf '%s\n' "BIN=$BIN" "ALPHABET=$ALPHABET" "KSIZE=$KSIZE" "INDEX_ARGS=${INDEX_ARGS:-}" \
    "SEARCH_ARGS=${SEARCH_ARGS:-}" "DATABASES=$DATABASES" "sha256=$(sha256sum < "$BIN")" \
    > "$OUT/settings.txt"

# tables BASE --uncorrected|"" [extra options of found_over_expected.py]
# Reads $WORK/hits.csv and the variables queries and db of search().
tables() {
    local base=$1 option=$2
    shift 2
    score --hits "$WORK/hits.csv" --queries "$Q/$queries.fasta" $option "$@" > "$base.tsv"
    if [[ $queries == *.sub8 ]]; then
        score --hits "$WORK/hits.csv" --queries "$Q/$queries.fasta" --database "$Q/$db.fasta" \
            --query-labels "$SHARED/uniprot/${queries%.sub8}.labels.tsv" \
            --target-labels "$SHARED/uniprot/$db.labels.tsv" $option > "$base.classes.tsv"
    fi
}

# search QUERIES DB [extra options of found_over_expected.py]
search() {
    local queries=$1 db=$2 base=$OUT/$1.on.$2
    shift 2
    "$BIN" search --query "$Q/$queries.fasta" --target "$WORK/$db.db" "${setting[@]}" \
        --max-evalue 100 --chain-max-gap 0 --chain-max-shift 0 ${search_args[@]+"${search_args[@]}"} \
        --output "$WORK/hits.csv" 2> "$base.log"
    tables "$base" "" "$@"
    tables "$base.uncorrected" --uncorrected "$@"
    gzip -c "$WORK/hits.csv" > "$base.hits.csv.gz"
    rm -f "$WORK/hits.csv"
}

own=(--own-species "$Q/ecoli.fasta" --source-queries "$Q/ecoli.sub8.fasta")
for db in $DATABASES; do
    "$BIN" index --input "$Q/$db.fasta" --output "$WORK/$db.db" "${setting[@]}" \
        --ka-survival-out "$OUT/$db.fit.csv" ${index_args[@]+"${index_args[@]}"} 2> "$OUT/$db.index.log"
    case $db in
        ecoli)
            search ecoli.sub8.shuffled ecoli "${own[@]}"
            for kind in .shuffled .reversed ""; do search "yeast.sub8$kind" ecoli; done ;;
        yeast)
            for kind in .shuffled .reversed ""; do search "ecoli.sub8$kind" yeast; done ;;
        *.random_db) search ecoli.sub8.random "$db" ;;
        *) echo "unknown database $db" >&2; exit 1 ;;
    esac
    rm -rf "${WORK:?}/$db.db"
done
touch "$OUT/finished"
echo finished
