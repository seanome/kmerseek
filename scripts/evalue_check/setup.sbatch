#!/bin/bash
#SBATCH --job-name=evalue-check-setup
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=evalue_check_setup_%j.log
# Make the query sets and build kmerseek at one commit, once for all E-value checks.
#   SHARED=<folder> REPO=<kmerseek clone> COMMIT=<commit> NAME=before sbatch setup.sbatch
# SHARED/uniprot must hold NAME.fasta and NAME.labels.tsv for ecoli (UP000000625) and yeast
# (UP000002311), downloaded from UniProt (see README.md). Writes SHARED/scripts (COMMIT's copy of
# the Python scripts, which run_checks.sbatch reads), SHARED/queries and SHARED/bin/kmerseek.NAME.
# Run one setup job at a time for a new SHARED: two would write the same query files.
set -euo pipefail

: "${SHARED:?}" "${REPO:?}" "${COMMIT:?}" "${NAME:?}"
module load system git/2.45.1 python/3.12.1 rust/1.90.0 llvm/17.0.6 cmake/3.31.4 gcc/14.2.0
# The llvm module puts its own C++ headers on CPATH, and gcc cannot compile RocksDB with them.
llvm=$(dirname "$(dirname "$(command -v clang)")")
CPATH=$(printf '%s' "${CPATH:-}" | tr ':' '\n' | { grep -v "^$llvm" || true; } | paste -sd: -)
export CPATH LIBCLANG_PATH=$llvm/lib CC=gcc CXX=g++ CARGO_HOME=$SCRATCH/.cargo
mkdir -p "$SHARED/bin" "$SHARED/scripts"
git -C "$REPO" archive "$COMMIT" | tar -x -C "$L_SCRATCH_JOB"
cp "$L_SCRATCH_JOB"/scripts/evalue_check/*.py "$SHARED/scripts/"
if [[ ! -d $SHARED/queries ]]; then
    python3 -m venv "$L_SCRATCH_JOB/venv"
    "$L_SCRATCH_JOB/venv/bin/pip" install --quiet screed==1.1.3
    "$L_SCRATCH_JOB/venv/bin/python" "$SHARED/scripts/make_queries.py" --out "$SHARED/queries.part" \
        "$SHARED/uniprot/ecoli.fasta" "$SHARED/uniprot/yeast.fasta"
    mv "$SHARED/queries.part" "$SHARED/queries"
fi
cd "$L_SCRATCH_JOB"
cargo build --release --locked --bin kmerseek
install -m 755 target/release/kmerseek "$SHARED/bin/kmerseek.$NAME"
git -C "$REPO" rev-parse "$COMMIT" > "$SHARED/bin/kmerseek.$NAME.commit"
"$SHARED/bin/kmerseek.$NAME" --version
