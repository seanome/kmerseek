#!/bin/bash
#SBATCH --job-name=evalue-alphabets
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=evalue_check_%x_%j.log
# Which way every alphabet gets K and r_database: index E. coli and yeast under each alphabet
# that `kmerseek index --help` lists, and read the path off the index log.
#   BIN=<kmerseek binary> SHARED=<folder made by setup.sbatch> OUT=<new folder> \
#       sbatch list_alphabets.sh
# ALPHABETS="a b" lists only those. Writes OUT/alphabets.tsv and one OUT/ALPHABET.DB.index.log each.
# k comes from alphabets.tsv beside this script (KSIZES). It changes neither the match
# probability nor the path, only how many regions the fit sees. For the alphabets on the closed
# form it is the largest k whose k-mer matches by chance at least as often as protein20's 5-mer.
set -euo pipefail

: "${BIN:?}" "${SHARED:?}" "${OUT:?}"
KSIZES=${KSIZES:-$SHARED/scripts/alphabets.tsv}
DATABASES=${DATABASES:-ecoli yeast}
# On Sherlock the binary needs this gcc's libstdc++.
if [[ -n ${SLURM_JOB_ID:-} ]]; then module load gcc/14.2.0; fi
WORK=${L_SCRATCH_JOB:-$(mktemp -d)}
export RAYON_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}

if [[ -e $OUT ]]; then echo "$OUT exists; give a new folder" >&2; exit 1; fi
mkdir -p "$OUT"

# The names under --alphabet: its "Possible values" list, or "[possible values: a, b]".
help=$("$BIN" index --help)
alphabets=$(awk '
    /--alphabet/ { on = 1; next }
    on && /^ +-.*--/ { exit }
    on && /^ +- / { sub(/:.*/, "", $2); print $2 }
    on && /\[possible values:/ {
        sub(/.*\[possible values: /, ""); sub(/\].*/, ""); gsub(/, /, "\n"); print
    }' <<< "$help")
alphabets=${ALPHABETS:-$alphabets}
[[ -n $alphabets ]] || { echo "no alphabets in \`kmerseek index --help\`" >&2; exit 1; }

# first NUMBER after TEXT in the log, or "none"
after() { grep -oE "$1 [0-9.]+" "$2" | head -1 | grep -oE '[0-9.]+$' || echo none; }

printf 'alphabet\tksize\tdatabase\tu\tlambda_database\tn_raw_scores\tpath\tk\tr_database\n' \
    > "$OUT/alphabets.tsv"
for alphabet in $alphabets; do
    ksize=$(awk -v a="$alphabet" '$1 == a { print $2 }' "$KSIZES")
    [[ -n $ksize ]] || { echo "$alphabet has no k in $KSIZES" >&2; exit 1; }
    for db in $DATABASES; do
        log=$OUT/$alphabet.$db.index.log
        "$BIN" index --input "$SHARED/queries/$db.fasta" --output "$WORK/list.db" \
            --alphabet "$alphabet" --ksize "$ksize" ${INDEX_ARGS:-} 2> "$log"
        rm -rf "$WORK/list.db"
        line=$(grep 'K and r_database: ' "$log" || true)
        path=$(sed -E 's/.*K and r_database: ([a-z ]+) \(.*/\1/' <<< "$line")
        # The closed-form line ends in its numbers; a fitted line's are in the line after it.
        k=$(after ', K' "$log"); r=$(after '; r_database' "$log")
        if [[ $path == "closed form" ]]; then k=$(after ': K' <(echo "$line")); r=1; fi
        printf '%s\t' "$alphabet" "$ksize" "$db" \
            "$(after 'match probability' "$log")" \
            "$(after 'closed(-form lambda| form)' "$log")" \
            "$(sed -E 's/.*\(([0-9.inf]+) raw scores.*/\1/' <<< "$line")" \
            "${path:-no fit}" "$k" >> "$OUT/alphabets.tsv"
        printf '%s\n' "$r" >> "$OUT/alphabets.tsv"
    done
done
cat "$OUT/alphabets.tsv"
