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
# SCRIPTS is the folder with closed_form_control.py and alphabets.tsv (default SHARED/scripts).
set -euo pipefail

: "${BIN:?}" "${SHARED:?}" "${OUT:?}" "${ALPHABETS:?}"
SCRIPTS=${SCRIPTS:-$SHARED/scripts}
module load python/3.12.1 gcc/14.2.0
export RAYON_NUM_THREADS=$SLURM_CPUS_PER_TASK
WORK=$L_SCRATCH_JOB
queries=$SHARED/queries/ecoli.sub8.random.fasta
if [[ -e $OUT ]]; then echo "$OUT exists; give a new folder" >&2; exit 1; fi
mkdir -p "$OUT"
for alphabet in $ALPHABETS; do
    ksize=$(awk -v a="$alphabet" '$1 == a { print $2 }' "$SCRIPTS/alphabets.tsv")
    setting=(--alphabet "$alphabet" --ksize "$ksize")
    "$BIN" index --input "$SHARED/queries/ecoli.random_db.fasta" --output "$WORK/random.db" \
        "${setting[@]}" --ka-constants closed-form --ka-survival-out "$OUT/$alphabet.fit.csv" \
        2> "$OUT/$alphabet.index.log"
    "$BIN" search --query "$queries" --target "$WORK/random.db" "${setting[@]}" \
        --max-evalue inf --output "$WORK/hits.csv" 2> "$OUT/$alphabet.search.log"
    echo "$alphabet k=$ksize"
    # A failed control is a result: go on to the next alphabet.
    python3 "$SCRIPTS/closed_form_control.py" --hits "$WORK/hits.csv" --queries "$queries" \
        --fit "$OUT/$alphabet.fit.csv" --ksize "$ksize" | tee "$OUT/$alphabet.control.tsv" ||
        echo "no control for $alphabet" >&2
    rm -rf "$WORK/random.db" "$WORK/hits.csv"
done
echo finished
