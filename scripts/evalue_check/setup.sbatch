#!/bin/bash
#SBATCH --job-name=evalue-check-setup
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=evalue_check_setup_%j.log
# Make the query sets and build kmerseek at one commit, once for all E-value checks.
#   SHARED=<folder> REPO=<kmerseek clone> COMMIT=<commit> NAME=before sbatch setup.sbatch
# SHARED/uniprot must hold ecoli.fasta and ecoli.labels.tsv (UP000000625), yeast.fasta and
# yeast.labels.tsv (UP000002311), downloaded from UniProt (see README.md). Writes
# SHARED/bin/kmerseek.NAME. The first run also makes what every later job reads: SHARED/scripts
# (from SCRIPTS_COMMIT, or REPO's HEAD), SHARED/python (screed) and SHARED/queries.
# Run one setup job at a time for a new SHARED: two would write the same files.
set -euo pipefail

: "${SHARED:?}" "${REPO:?}" "${COMMIT:?}" "${NAME:?}"
module load system git/2.45.1 python/3.12.1 rust/1.90.0 llvm/17.0.6 cmake/3.31.4 gcc/14.2.0
# The llvm module puts its own C++ headers on CPATH, and gcc cannot compile RocksDB with them.
llvm=$(dirname "$(dirname "$(command -v clang)")")
CPATH=$(printf '%s' "${CPATH:-}" | tr ':' '\n' | { grep -v "^$llvm" || true; } | paste -sd: -)
export CPATH LIBCLANG_PATH=$llvm/lib CC=gcc CXX=g++ CARGO_HOME=$SCRATCH/.cargo
mkdir -p "$SHARED/bin"
# The scripts and queries stay as the first run made them, so that every kmerseek is scored alike.
if [[ ! -d $SHARED/scripts ]]; then
    mkdir -p "$SHARED/scripts.part"
    git -C "$REPO" archive "${SCRIPTS_COMMIT:-HEAD}" scripts/evalue_check |
        tar -x --strip-components 2 -C "$SHARED/scripts.part"
    git -C "$REPO" rev-parse "${SCRIPTS_COMMIT:-HEAD}" > "$SHARED/scripts.part/commit"
    mv "$SHARED/scripts.part" "$SHARED/scripts"
fi
export PYTHONPATH=$SHARED/python
python3 -c "import screed" 2> /dev/null ||
    python3 -m pip install --quiet --target "$SHARED/python" screed==1.2.0
if [[ ! -d $SHARED/queries ]]; then
    python3 "$SHARED/scripts/make_queries.py" --out "$SHARED/queries.part" \
        "$SHARED/uniprot/ecoli.fasta" "$SHARED/uniprot/yeast.fasta"
    mv "$SHARED/queries.part" "$SHARED/queries"
fi
git -C "$REPO" archive "$COMMIT" | tar -x -C "$L_SCRATCH_JOB"
cd "$L_SCRATCH_JOB"
cargo build --release --locked --bin kmerseek
install -m 755 target/release/kmerseek "$SHARED/bin/kmerseek.$NAME"
git -C "$REPO" rev-parse "$COMMIT" > "$SHARED/bin/kmerseek.$NAME.commit"
"$SHARED/bin/kmerseek.$NAME" --version
