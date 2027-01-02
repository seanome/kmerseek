#!/bin/bash
#SBATCH --job-name=supp-evalue-build
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=%x_%j.log
# Build kmerseek from a source folder: SRC=<unpacked commit> NAME=<short commit> WORK=<folder>
# Writes WORK/bin/kmerseek.NAME and WORK/bin/index_help.NAME.txt
set -euo pipefail
: "${SRC:?}" "${NAME:?}" "${WORK:?}"
# python brings ncurses, whose libtinfo.so.6 libclang needs.
module load system python/3.12.1 rust/1.90.0 llvm/17.0.6 cmake/3.31.4 gcc/14.2.0
# The llvm module puts its own C++ headers on CPATH, and gcc cannot compile RocksDB with them.
llvm=$(dirname "$(dirname "$(command -v clang)")")
CPATH=$(printf '%s' "${CPATH:-}" | tr ':' '\n' | { grep -v "^$llvm" || true; } | paste -sd: -)
export CPATH LIBCLANG_PATH=$llvm/lib CC=gcc CXX=g++ CARGO_HOME=$SCRATCH/.cargo
mkdir -p "$WORK/bin"
cp -r "$SRC" "$L_SCRATCH_JOB/src"
cd "$L_SCRATCH_JOB/src"
cargo build --release --locked --bin kmerseek
install -m 755 target/release/kmerseek "$WORK/bin/kmerseek.$NAME"
"$WORK/bin/kmerseek.$NAME" --version
"$WORK/bin/kmerseek.$NAME" index --help > "$WORK/bin/index_help.$NAME.txt"
