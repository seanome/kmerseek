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
# (UP000002311), downloaded from UniProt (see README.md). Writes SHARED/queries and
# SHARED/bin/kmerseek.NAME.
set -euo pipefail

: "${SHARED:?}" "${REPO:?}" "${COMMIT:?}" "${NAME:?}"
module load system git/2.45.1 python/3.12.1 rust/1.90.0 llvm/17.0.6 cmake/3.31.4 gcc/14.2.0
# The llvm module puts its own C++ headers on CPATH, and gcc cannot compile RocksDB with them.
llvm=$(dirname "$(dirname "$(command -v clang)")")
CPATH=$(printf '%s' "${CPATH:-}" | tr ':' '\n' | { grep -v "^$llvm" || true; } | paste -sd: -)
export CPATH LIBCLANG_PATH=$llvm/lib CC=gcc CXX=g++ CARGO_HOME=$SCRATCH/.cargo
mkdir -p "$SHARED/bin"
if [[ ! -d $SHARED/queries ]]; then
    # A folder per job, because one setup job per binary can run at the same time. The queries are
    # the same in each, so the first to finish puts them in place.
    part=$SHARED/queries.part.$SLURM_JOB_ID
    python3 "$SHARED/scripts/make_queries.py" --out "$part" \
        "$SHARED/uniprot/ecoli.fasta" "$SHARED/uniprot/yeast.fasta"
    mv -T "$part" "$SHARED/queries" || { [[ -d $SHARED/queries ]] && rm -r "$part"; }
fi
git -C "$REPO" archive "$COMMIT" | tar -x -C "$L_SCRATCH_JOB"
cd "$L_SCRATCH_JOB"
cargo build --release --locked --bin kmerseek
install -m 755 target/release/kmerseek "$SHARED/bin/kmerseek.$NAME"
git -C "$REPO" rev-parse "$COMMIT" > "$SHARED/bin/kmerseek.$NAME.commit"
"$SHARED/bin/kmerseek.$NAME" --version
