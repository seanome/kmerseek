#!/bin/bash
#SBATCH --job-name=evalue-check
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=03:00:00
#SBATCH --output=evalue_check_%x_%j.log
# Index four databases, search nine query sets and count chance pairs, for one kmerseek binary
# and one kmerseek setting. Submit from anywhere on Sherlock:
#   BIN=<kmerseek binary> SHARED=<folder made by setup.sbatch> OUT=<new folder> \
#   ALPHABET=hp_lehninger2 KSIZE=15 [INDEX_ARGS="--flag x"] [SEARCH_ARGS="--flag y"] \
#       sbatch run_checks.sbatch
# SHARED/scripts must hold a copy of this folder, SHARED/python and SHARED/queries come from
# setup.sbatch. E. coli is the database to choose on; yeast is for one check after the choice is
# made. The default is both species and their random databases, all in one OUT. area_tables.py
# reads one folder for each database, so for it submit one job each for ecoli, ecoli.random_db, yeast
# and yeast.random_db, with DATABASES=DB, OUT=DIR/ALPHABET.AREA.DB and
# INDEX_ARGS="--ka-area AREA".
# Time and memory: the longest runs so far, a two-class alphabet at k = 18 on yeast and its random
# database with --ka-queries 5000 --ka-reference-shuffles 5, took 1 h 46 min and 4.1 GB.
# Writes into OUT: DB.fit.csv, DB.index.log, QUERIES.on.DB.log, .hits.csv.gz and .tsv
# (found over expected), and QUERIES.on.DB.classes.tsv for real queries.
set -euo pipefail

: "${BIN:?}" "${SHARED:?}" "${OUT:?}" "${ALPHABET:?}" "${KSIZE:?}"
DATABASES=${DATABASES:-ecoli ecoli.random_db yeast yeast.random_db}
# Sherlock has bash 4.2, where set -u refuses a plain "${list[@]}" of an empty list.
read -ra index_args <<< "${INDEX_ARGS:-}"
read -ra search_args <<< "${SEARCH_ARGS:-}"
setting=(--alphabet "$ALPHABET" --ksize "$KSIZE")
module load python/3.12.1 gcc/14.2.0
export RAYON_NUM_THREADS=$SLURM_CPUS_PER_TASK PYTHONPATH=$SHARED/python
Q=$SHARED/queries
WORK=$L_SCRATCH_JOB
score() { python3 "$SHARED/scripts/found_over_expected.py" "$@"; }

if [[ ! -f $SHARED/scripts/found_over_expected.py || ! -d $SHARED/python ]]; then
    echo "$SHARED needs scripts/ (a copy of this folder) and python/ (setup.sbatch)" >&2; exit 1
fi
# mkdir without -p refuses a folder that is there, also when two jobs start together.
mkdir -p "$(dirname "$OUT")"
mkdir "$OUT" || { echo "give a new folder" >&2; exit 1; }
printf '%s\n' "BIN=$BIN" "ALPHABET=$ALPHABET" "KSIZE=$KSIZE" "INDEX_ARGS=${INDEX_ARGS:-}" \
    "SEARCH_ARGS=${SEARCH_ARGS:-}" "DATABASES=$DATABASES" "sha256=$(sha256sum < "$BIN")" \
    > "$OUT/settings.txt"

# search QUERIES DB [extra options of found_over_expected.py]
search() {
    local queries=$1 db=$2 base=$OUT/$1.on.$2
    shift 2
    "$BIN" search --query "$Q/$queries.fasta" --target "$WORK/$db.db" "${setting[@]}" \
        --max-evalue 100 --chain-max-gap 0 --chain-max-shift 0 ${search_args[@]+"${search_args[@]}"} \
        --output "$WORK/hits.csv" 2> "$base.log"
    score --hits "$WORK/hits.csv" --queries "$Q/$queries.fasta" "$@" > "$base.tsv"
    if [[ $queries == *.sub8 ]]; then
        score --hits "$WORK/hits.csv" --queries "$Q/$queries.fasta" --database "$Q/$db.fasta" \
            --query-labels "$SHARED/uniprot/${queries%.sub8}.labels.tsv" \
            --target-labels "$SHARED/uniprot/$db.labels.tsv" > "$base.classes.tsv"
    fi
    gzip -c "$WORK/hits.csv" > "$base.hits.csv.gz"
    rm -f "$WORK/hits.csv"
}

own=(--own-species "$Q/ecoli.fasta" --source-queries "$Q/ecoli.sub8.fasta")
for db in $DATABASES; do
    "$BIN" index --input "$Q/$db.fasta" --output "$WORK/$db.db" "${setting[@]}" \
        --ka-survival-out "$OUT/$db.fit.csv" ${index_args[@]+"${index_args[@]}"} 2> "$OUT/$db.index.log"
    # The index command also succeeds when it stores no fit, or one with the other count of places.
    if grep -E 'nothing stored|was asked for' "$OUT/$db.index.log" >&2; then exit 1; fi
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
echo finished
