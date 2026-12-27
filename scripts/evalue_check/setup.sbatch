#!/bin/bash
#SBATCH --job-name=evalue-check-setup
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=evalue_check_setup_%j.log
# Make the query sets and build kmerseek at one commit, once for all E-value checks.
#   SHARED=<folder> REPO=<kmerseek clone> COMMIT=<commit> NAME=before sbatch setup.sbatch
# SHARED/scripts must hold a copy of this folder.
# SHARED/uniprot must hold NAME.fasta and NAME.labels.tsv for ecoli (UP000000625) and yeast
# (UP000002311), downloaded from UniProt (see README.md). Writes SHARED/python
# (screed, which the scripts read FASTA with), SHARED/queries and SHARED/bin/kmerseek.NAME.
set -euo pipefail

: "${SHARED:?}" "${REPO:?}" "${COMMIT:?}" "${NAME:?}"
# One assignment a line: set -e only sees the last command substitution of a line.
SHARED=$(realpath "$SHARED")
REPO=$(realpath "$REPO")
module load system git/2.45.1 python/3.12.1 rust/1.90.0 llvm/17.0.6 cmake/3.31.4 gcc/14.2.0
# The llvm module puts its own C++ headers on CPATH, and gcc cannot compile RocksDB with them.
llvm=$(dirname "$(dirname "$(command -v clang)")")
CPATH=$(printf '%s' "${CPATH:-}" | tr ':' '\n' | { grep -v "^$llvm" || true; } | paste -sd: -)
export CPATH LIBCLANG_PATH=$llvm/lib CC=gcc CXX=g++ CARGO_HOME=$SCRATCH/.cargo
mkdir -p "$SHARED/bin"
# The commit itself, for a tag or a branch too, and read once: a branch can move during the build.
COMMIT=$(git -C "$REPO" rev-parse --verify "$COMMIT^{commit}")
# keep PART FINAL: move a finished folder into place, or drop it when another job was first.
keep() {
    local problem
    if problem=$(mv -T "$1" "$2" 2>&1); then return; fi
    if [[ -d $2 ]]; then rm -rf "$1"; else echo "$problem" >&2; return 1; fi
}
if [[ ! -d $SHARED/python ]]; then
    part=$SHARED/python.part.$SLURM_JOB_ID
    python3 -m pip install --quiet --target "$part" screed==1.2.0
    keep "$part" "$SHARED/python"
fi
export PYTHONPATH=$SHARED/python
if [[ ! -d $SHARED/queries ]]; then
    part=$SHARED/queries.part.$SLURM_JOB_ID
    python3 "$SHARED/scripts/make_queries.py" --out "$part" \
        "$SHARED/uniprot/ecoli.fasta" "$SHARED/uniprot/yeast.fasta"
    keep "$part" "$SHARED/queries"
fi
git -C "$REPO" archive "$COMMIT" | tar -x -C "$L_SCRATCH_JOB"
cd "$L_SCRATCH_JOB"
cargo build --release --locked --bin kmerseek
install -m 755 target/release/kmerseek "$SHARED/bin/kmerseek.$NAME"
echo "$COMMIT" > "$SHARED/bin/kmerseek.$NAME.commit"
"$SHARED/bin/kmerseek.$NAME" --version
