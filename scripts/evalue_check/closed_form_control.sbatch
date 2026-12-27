#!/bin/bash
#SBATCH --job-name=evalue-control
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=evalue_check_%x_%j.log
# closed_form_control.py for each alphabet: random E. coli proteins against the random E. coli
# database, every hit kept, K from the closed form.
#   BIN=<kmerseek binary> SHARED=<folder made by setup.sbatch> OUT=<new folder> \
#       ALPHABETS="protein20 sdm12" sbatch closed_form_control.sbatch
# QUERIES is another FASTA of random proteins (default SHARED/queries/ecoli.sub8.random.fasta), not
# one drawn from the database's seed. ecoli.random_x3.fasta gives 24 times more pairs.
# SCRIPTS is the folder with closed_form_control.py and alphabets.tsv (default SHARED/scripts).
set -euo pipefail

: "${BIN:?}" "${SHARED:?}" "${OUT:?}" "${ALPHABETS:?}"
SCRIPTS=${SCRIPTS:-$SHARED/scripts}
module load python/3.12.1 gcc/14.2.0
export RAYON_NUM_THREADS=$SLURM_CPUS_PER_TASK
WORK=$(mktemp -d "$L_SCRATCH_JOB/XXXXXX")
trap 'rm -rf "$WORK"' EXIT
queries=${QUERIES:-$SHARED/queries/ecoli.sub8.random.fasta}
if [[ -e $OUT ]]; then echo "$OUT exists; give a new folder" >&2; exit 1; fi
mkdir -p "$OUT"
for alphabet in $ALPHABETS; do
    ksize=$(awk -v a="$alphabet" '$1 == a { print $2 }' "$SCRIPTS/alphabets.tsv")
    setting=(--alphabet "$alphabet" --ksize "$ksize")
    "$BIN" index --input "$SHARED/queries/ecoli.random_db.fasta" --output "$WORK/random.db" \
        "${setting[@]}" --ka-constants closed-form --ka-survival-out "$OUT/$alphabet.fit.csv" \
        2> "$OUT/$alphabet.index.log"
    "$BIN" search --query "$queries" --target "$WORK/random.db" "${setting[@]}" \
        --max-evalue inf --min-shared-kmers 1 --output "$WORK/hits.csv" 2> "$OUT/$alphabet.search.log"
    echo "$alphabet k=$ksize"
    # Too few pairs (status 3) is a result: go on to the next alphabet. Anything else stops the job.
    status=0
    python3 "$SCRIPTS/closed_form_control.py" --hits "$WORK/hits.csv" --queries "$queries" \
        --targets "$SHARED/queries/ecoli.random_db.fasta" --fit "$OUT/$alphabet.fit.csv" --ksize "$ksize" > "$OUT/$alphabet.control.tsv" || status=$?
    case $status in
        0) cat "$OUT/$alphabet.control.tsv" ;;
        3) rm "$OUT/$alphabet.control.tsv"; echo "too few pairs for $alphabet" >&2 ;;
        *) exit "$status" ;;
    esac
    rm -rf "$WORK/random.db" "$WORK/hits.csv"
done
echo finished
