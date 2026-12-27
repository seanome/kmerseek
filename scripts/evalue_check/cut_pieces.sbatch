#!/bin/bash
#SBATCH --job-name=evalue-cut-pieces
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=evalue_check_%x_%j.log
# Search shuffled E. coli proteins of 500 and more residues whole and cut into 100-residue
# pieces, and count chance pairs in both. Same variables as run_checks.sbatch but
# DATABASES, since the database is always E. coli, and SCRIPTS, the folder this file is in.
# Writes whole.tsv, pieces.tsv and settings.txt into OUT.
set -euo pipefail

: "${BIN:?}" "${SHARED:?}" "${SCRIPTS:?}" "${OUT:?}" "${ALPHABET:?}" "${KSIZE:?}"
read -ra index_args <<< "${INDEX_ARGS:-}"
read -ra search_args <<< "${SEARCH_ARGS:-}"
setting=(--alphabet "$ALPHABET" --ksize "$KSIZE")
module load python/3.12.1 gcc/14.2.0
# Whole paths, because the job works in another folder.
# One assignment a line: set -e only sees the last command substitution of a line.
BIN=$(realpath "$BIN")
SHARED=$(realpath "$SHARED")
SCRIPTS=$(realpath "$SCRIPTS")
export RAYON_NUM_THREADS=$SLURM_CPUS_PER_TASK PYTHONPATH=$SHARED/python
Q=$SHARED/queries
# mkdir without -p refuses a folder that is there, also when two jobs start together.
mkdir -p "$(dirname "$OUT")"
mkdir "$OUT" || { echo "give a new folder" >&2; exit 1; }
OUT=$(realpath "$OUT")
printf '%s\n' "BIN=$BIN" "ALPHABET=$ALPHABET" "KSIZE=$KSIZE" "INDEX_ARGS=${INDEX_ARGS:-}" \
    "SEARCH_ARGS=${SEARCH_ARGS:-}" "sha256=$(sha256sum < "$BIN")" > "$OUT/settings.txt"
cd "$L_SCRATCH_JOB"
python3 "$SCRIPTS/cut_pieces.py" --queries "$Q/ecoli.sub8.shuffled.fasta" \
    --source-queries "$Q/ecoli.sub8.fasta" --out . | tee "$OUT/queries.txt"
"$BIN" index --input "$Q/ecoli.fasta" --output ecoli.db "${setting[@]}" \
    ${index_args[@]+"${index_args[@]}"} 2> "$OUT/index.log"
# The index command also succeeds when it stores no fit, or one with the other count of places.
if grep -E 'nothing stored|was asked for' "$OUT/index.log" >&2; then exit 1; fi
for kind in whole pieces; do
    "$BIN" search --query $kind.fasta --target ecoli.db "${setting[@]}" --max-evalue 100 \
        --chain-max-gap 0 --chain-max-shift 0 ${search_args[@]+"${search_args[@]}"} \
        --output $kind.csv 2> "$OUT/$kind.log"
    python3 "$SCRIPTS/found_over_expected.py" --hits $kind.csv --queries $kind.fasta \
        --own-species "$Q/ecoli.fasta" --source-queries $kind.source.fasta > "$OUT/$kind.tsv"
done
echo finished
