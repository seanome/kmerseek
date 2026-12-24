#!/bin/bash
#SBATCH --job-name=chain-evalue-check
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=chain_evalue_check_%j.log
# What a change to the chains' E-values does to 25 proteins and their shuffles: the commit in
# OLD_SHA (default: PR 185, whose chains use the number of targets) against this branch.
# docs/chain-evalue/check.md is this script's run on PR 185 against 0.6.1, 84cda78.
# Queries: the 25 BCL-2-like proteins of the test fixture. Targets: the same 25 plus their 500
# dipeptide shuffles (20 each). Each build indexes the targets itself and searches them three
# ways, every pair written (--max-evalue inf):
#   nochain    the defaults
#   chain30    --chain-max-gap 30 --chain-max-shift 10 (the analysis pipelines' setting)
#   chain100   --chain-max-gap 100 --chain-max-shift 50
# scripts/compare_chain_evalues.py compares the builds and says when the job fails.
# It also writes bcl2_25.hp.k12.nochain.csv, the input of scripts/plot_bclxl_bok_regions.py.
# Run from the repository root, on the new branch: sbatch scripts/chain_evalue_check.sbatch
# Writes chain_evalue_check_JOBID/ with the search CSVs, the TSVs and commits.txt.
# Then, in the kmerseek environment, scripts/check_weak_chains.py makes the committed
# docs/chain-evalue/check_JOBID_chains.tsv from the CSVs. It is not the job's own chains.tsv.
# Memory: the 0.6.1 check, one build and one search at a time, peaked at 9.5 GB; here two
# builds, then three alphabets, run at a time.
set -euo pipefail

module load system git/2.45.1 python/3.12.1 rust/1.90.0 llvm/17.0.6 cmake/3.31.4 gcc/14.2.0
LLVM_ROOT=/share/software/user/open/llvm/17.0.6
CPATH=$(printf '%s' "${CPATH:-}" | tr ':' '\n' | { grep -v "^$LLVM_ROOT" || true; } | paste -sd: -)
export CPATH LIBCLANG_PATH=$LLVM_ROOT/lib CC=gcc CXX=g++ CARGO_HOME=$SCRATCH/.cargo
export CARGO_BUILD_JOBS=4 RAYON_NUM_THREADS=2
OUT=$PWD/chain_evalue_check_${SLURM_JOB_ID:?Run this script with sbatch}
WORK=${L_SCRATCH_JOB:-$OUT/work}  # builds and indexes; the node's own disk, emptied at job end
mkdir -p "$OUT" "$WORK"
OLD_SRC=$WORK/old_src
NEW_SRC=$WORK/new_src  # its own checkout, so that a branch switch meanwhile changes nothing
cleanup() {
    git worktree remove --force "$OLD_SRC" 2>/dev/null || true
    git worktree remove --force "$NEW_SRC" 2>/dev/null || true
    rm -rf "$OUT/work"
}
trap cleanup EXIT
cleanup  # what an earlier start of this job left, if its node failed
mkdir -p "$WORK"

# Waits for the background jobs in `pids`; stops the script when one failed.
pids=()
wait_all() {
    local pid
    for pid in "${pids[@]}"; do wait "$pid"; done
    pids=()
}

git diff --quiet HEAD -- || { echo "uncommitted changes: commit them first" >&2; exit 1; }
OLD_SHA=${OLD_SHA:-4d0e487116d094282d1a6b47672fbabcfb3931c7}  # PR 185
git fetch -q origin "$OLD_SHA"
git worktree add -q --detach "$OLD_SRC" "$OLD_SHA"
NEW_SHA=$(git rev-parse HEAD)
git worktree add -q --detach "$NEW_SRC" "$NEW_SHA"
printf 'new=%s\nold=%s\n' "$NEW_SHA" "$OLD_SHA" > "$OUT/commits.txt"
(cd "$NEW_SRC" && CARGO_TARGET_DIR=$WORK/target_new cargo build --release --bin kmerseek) &
pids+=($!)
(cd "$OLD_SRC" && CARGO_TARGET_DIR=$WORK/target_old cargo build --release --bin kmerseek) &
pids+=($!)
wait_all
OLD=$WORK/target_old/release/kmerseek
NEW=$WORK/target_new/release/kmerseek

FASTAS=$NEW_SRC/tests/testdata/fasta
QUERIES=$FASTAS/bcl2_first25_uniprotkb_accession_O43236_OR_accession_2025_02_06.fasta.gz
DECOYS=$FASTAS/bcl2_25_shuffled_2mer_20x_seed1.fasta.gz
{ gzip -dc "$QUERIES"; gzip -dc "$DECOYS"; } > "$WORK/targets.fasta"

# Index and search one alphabet with both builds.
check_alphabet() {
    local alphabet=$1 k=$2 build bin idx mode name gap shift_
    for build in old new; do
        bin=$OLD
        [[ $build == new ]] && bin=$NEW
        idx=$WORK/$alphabet.k$k.$build.db
        "$bin" index --input "$WORK/targets.fasta" --output "$idx" --ksize "$k" \
            --alphabet "$alphabet"
        for mode in nochain:0:0 chain30:30:10 chain100:100:50; do
            IFS=: read -r name gap shift_ <<< "$mode"
            "$bin" search --query "$QUERIES" --target "$idx" --ksize "$k" \
                --alphabet "$alphabet" --max-evalue inf \
                --chain-max-gap "$gap" --chain-max-shift "$shift_" \
                --output "$OUT/$alphabet.k$k.$build.$name.csv"
        done
    done
}
check_alphabet hp_lehninger2 15 &
pids+=($!)
check_alphabet gbmr4 10 &
pids+=($!)
check_alphabet protein20 5 &
pids+=($!)
wait_all

"$NEW" index --input "$QUERIES" --output "$WORK/bcl2_25.db" --ksize 12 --alphabet hp \
    --ka-queries 0
"$NEW" search --query "$QUERIES" --target "$WORK/bcl2_25.db" --ksize 12 --alphabet hp \
    --output "$OUT/bcl2_25.hp.k12.nochain.csv" --max-evalue inf \
    --extend-mismatch-penalty 2 --ka-k 0.03 --pr-same-from pair

python3 "$NEW_SRC/scripts/compare_chain_evalues.py" "$OUT"
