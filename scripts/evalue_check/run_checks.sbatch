#!/bin/bash
#SBATCH --job-name=evalue-check
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=evalue_check_%x_%j.log
# Index four databases, search nine query sets and count chance pairs, for one kmerseek binary
# and one kmerseek setting. Submit from anywhere on Sherlock:
#   BIN=<kmerseek binary> SHARED=<folder made by setup.sbatch> OUT=<folder> \
#   ALPHABET=hp_lehninger2 KSIZE=15 [INDEX_ARGS="--flag x"] [SEARCH_ARGS="--flag y"] \
#       sbatch run_checks.sbatch
# E. coli is the database to choose on. Set DATABASES="yeast yeast.random_db" for the one check
# on yeast after the choice is made, with the same OUT; the default is both species.
# When an index stores no fit, its searches report the run E-value (exact runs) instead, which
# says nothing about the fit: the job then writes DB.no_fit beside their results and says so.
# Writes into OUT: DB.settings.txt, DB.fit.csv, DB.index.log, QUERIES.on.DB.log, .hits.csv.gz and .tsv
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

# A new run writes only one of fit.csv and no_fit, so the other could be left from an earlier run.
for db in $DATABASES; do
    for file in "$OUT/$db".{settings.txt,fit.csv,no_fit}; do
        if [[ -e $file ]]; then echo "$file is there already: give another OUT" >&2; exit 1; fi
    done
done
mkdir -p "$OUT"
sha256=$(sha256sum < "$BIN")
scripts=$(cat "$SHARED/scripts/commit" 2> /dev/null || echo unknown)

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
    printf '%s\n' "BIN=$BIN" "ALPHABET=$ALPHABET" "KSIZE=$KSIZE" "INDEX_ARGS=${INDEX_ARGS:-}" \
        "SEARCH_ARGS=${SEARCH_ARGS:-}" "DATABASE=$db" "sha256=$sha256" "scripts=$scripts" \
        > "$OUT/$db.settings.txt"
    "$BIN" index --input "$Q/$db.fasta" --output "$WORK/$db.db" "${setting[@]}" \
        --ka-survival-out "$OUT/$db.fit.csv" ${index_args[@]+"${index_args[@]}"} 2> "$OUT/$db.index.log"
    if [[ ! -s $OUT/$db.fit.csv ]]; then
        echo "$db: no fit was stored, so its results use the run E-value" | tee "$OUT/$db.no_fit"
    fi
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
