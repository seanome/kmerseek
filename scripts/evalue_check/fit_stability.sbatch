#!/bin/bash
#SBATCH --job-name=fit-stability
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=fit_stability_%x_%j.log
# Fit one kmerseek setting on four draws of calibration proteins (--ka-seed 1 to 4), on
# E. coli, yeast and the random E. coli database, with the kmerseek built before the change
# (BEFORE) and the one that also fits two halves (BIN).
#   BIN=<binary> BEFORE=<binary> SHARED=<folder made by setup.sbatch> OUT=<new folder> \
#   ALPHABET=hp_lehninger2 KSIZE=15 sbatch fit_stability.sbatch
# Writes into OUT, for each DB and seed, DB.seedN.index.log and DB.seedN.fit.csv from BIN and
# the same under before/ from BEFORE. A refused fit writes no CSV. Stops when the two binaries
# do not write the same fit CSV, byte for byte. Read the logs with fit_stability_table.py.
set -euo pipefail

: "${BIN:?}" "${BEFORE:?}" "${SHARED:?}" "${OUT:?}" "${ALPHABET:?}" "${KSIZE:?}"
module load gcc/14.2.0
export RAYON_NUM_THREADS=$SLURM_CPUS_PER_TASK
if [[ -e $OUT ]]; then echo "$OUT exists; give a new folder" >&2; exit 1; fi
mkdir -p "$OUT/before"

# fit BINARY DB SEED NAME: index DB, keep the log and the fit CSV as NAME.*
fit() {
    "$1" index --input "$SHARED/queries/$2.fasta" --output "$L_SCRATCH_JOB/index.db" \
        --alphabet "$ALPHABET" --ksize "$KSIZE" --ka-seed "$3" \
        --ka-survival-out "$4.fit.csv" 2> "$4.index.log"
    rm -rf "$L_SCRATCH_JOB/index.db"
}

for db in ecoli yeast ecoli.random_db; do
    for seed in 1 2 3 4; do
        name=$db.seed$seed
        fit "$BIN" "$db" "$seed" "$OUT/$name"
        fit "$BEFORE" "$db" "$seed" "$OUT/before/$name"
        if [[ ! -e $OUT/$name.fit.csv && ! -e $OUT/before/$name.fit.csv ]]; then
            echo "$name: fit refused before and after"
            continue
        fi
        cmp "$OUT/before/$name.fit.csv" "$OUT/$name.fit.csv"
        echo "$name: fit CSV identical before and after"
    done
done
echo finished
