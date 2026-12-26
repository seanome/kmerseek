#!/bin/bash
#SBATCH --job-name=evalue-cut-pieces
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=evalue_check_%x_%j.log
# Search shuffled E. coli proteins of 500 and more residues whole and cut into 100-residue
# pieces, and count chance pairs in both. Same variables as run_checks.sbatch, and SCRIPTS,
# the folder this file is in. Writes whole.tsv and pieces.tsv into OUT.
set -euo pipefail

: "${BIN:?}" "${SHARED:?}" "${SCRIPTS:?}" "${OUT:?}" "${ALPHABET:?}" "${KSIZE:?}"
read -ra index_args <<< "${INDEX_ARGS:-}"
setting=(--alphabet "$ALPHABET" --ksize "$KSIZE")
module load python/3.12.1 gcc/14.2.0
export RAYON_NUM_THREADS=$SLURM_CPUS_PER_TASK
Q=$SHARED/queries
if [[ -e $OUT ]]; then echo "$OUT exists; give a new folder" >&2; exit 1; fi
mkdir -p "$OUT"
cd "$L_SCRATCH_JOB"
python3 "$SCRIPTS/cut_pieces.py" --queries "$Q/ecoli.sub8.shuffled.fasta" \
    --source-queries "$Q/ecoli.sub8.fasta" --out . | tee "$OUT/queries.txt"
"$BIN" index --input "$Q/ecoli.fasta" --output ecoli.db "${setting[@]}" \
    ${index_args[@]+"${index_args[@]}"} 2> "$OUT/index.log"
for kind in whole pieces; do
    "$BIN" search --query $kind.fasta --target ecoli.db "${setting[@]}" --max-evalue 100 \
        --chain-max-gap 0 --chain-max-shift 0 --output $kind.csv 2> "$OUT/$kind.log"
    python3 "$SCRIPTS/found_over_expected.py" --hits $kind.csv --queries $kind.fasta \
        --own-species "$Q/ecoli.fasta" --source-queries $kind.source.fasta > "$OUT/$kind.tsv"
done
echo finished
