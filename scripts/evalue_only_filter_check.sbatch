#!/bin/bash
#SBATCH --job-name=evalue-only-filter
#SBATCH --account=ayeletv
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:30:00
#SBATCH --output=evalue_only_filter_%j.log
# Which pairs the search keeps under the 0.6.0 release's filter (whole-protein Poisson
# p <= 0.05 or best region Poisson score >= 1.3) and under this branch's --max-evalue 10.
# Queries: the 25 BCL-2-like proteins of the test fixture. Targets: the same 25 plus their
# 500 dipeptide shuffles (20 each, scripts/shuffle_fasta_2mer.py --seed 1). A query's own
# 20 shuffles are left out, as in README "One cutoff across alphabets". Each kept pair is
# counted as one of:
#   bcl2_family  both proteins hold a Pfam Bcl-2 domain (PF00452): 10 proteins, 90 pairs
#   other_real   two fixture proteins, at least one without the Bcl-2 domain: 510 pairs
#   decoy        a shuffle of another fixture protein: 25 x 480 = 12,000 pairs
# Also rewrites scripts/testdata/ced9_vs_bcl2_25.hp.k12.search.csv with this branch.
# Run from the repository root, on this branch:
#   sbatch scripts/evalue_only_filter_check.sbatch
# Writes evalue_only_filter_JOBID/kept.tsv and prints it to the log.
set -euo pipefail

module load system git/2.45.1 python/3.12.1 rust/1.90.0 llvm/17.0.6 cmake/3.31.4 gcc/14.2.0
LLVM_ROOT=/share/software/user/open/llvm/17.0.6
CPATH=$(printf '%s' "${CPATH:-}" | tr ':' '\n' | { grep -v "^$LLVM_ROOT" || true; } | paste -sd: -)
export CPATH LIBCLANG_PATH=$LLVM_ROOT/lib CC=gcc CXX=g++ CARGO_HOME=$SCRATCH/.cargo

export CARGO_BUILD_JOBS=${SLURM_CPUS_PER_TASK:-4}
export RAYON_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
OUT=$PWD/evalue_only_filter_${SLURM_JOB_ID:?Run this script with sbatch}
mkdir "$OUT"

# Two builds: this branch, and the pinned release commit before E-value filtering.
cargo build --release --bin kmerseek
NEW=$PWD/target/release/kmerseek
OLD_SHA=7fc717401f1b08f7454641ded436677ac0b9efb8
git fetch -q origin "$OLD_SHA"
printf "new=%s\nold=%s\n" "$(git rev-parse HEAD)" "$OLD_SHA" > "$OUT/commits.txt"
OLD_SRC=$OUT/release-0.6.0
git worktree add -q --detach "$OLD_SRC" "$OLD_SHA"
(cd "$OLD_SRC" && CARGO_TARGET_DIR=$OUT/target_old cargo build --release --bin kmerseek)
OLD=$OUT/target_old/release/kmerseek

FIXTURE=tests/testdata/fasta/bcl2_first25_uniprotkb_accession_O43236_OR_accession_2025_02_06.fasta.gz
DECOYS=tests/testdata/fasta/bcl2_25_shuffled_2mer_20x_seed1.fasta.gz
{ gzip -dc "$FIXTURE"; gzip -dc "$DECOYS"; } > "$OUT/targets.fasta"

# The visualize_search fixture: CED-9 against the 25 proteins, exact, every pair written.
"$NEW" index --input "$FIXTURE" --output "$OUT/fixture_idx.db" --ksize 12 \
    --alphabet hp_lehninger2
"$NEW" search --query tests/testdata/fasta/ced9.fasta --target "$OUT/fixture_idx.db" \
    --output scripts/testdata/ced9_vs_bcl2_25.hp.k12.search.csv --ksize 12 \
    --alphabet hp_lehninger2 --min-shared-kmers 0 --extend-mismatch-penalty 0 \
    --max-evalue inf

for spec in hp_lehninger2:15 gbmr4:10 protein20:5; do
    alphabet=${spec%:*}
    k=${spec#*:}
    for build in old new; do
        bin=$OLD
        [[ $build == new ]] && bin=$NEW
        idx=$OUT/$alphabet.k$k.$build.db
        "$bin" index --input "$OUT/targets.fasta" --output "$idx" --ksize "$k" \
            --alphabet "$alphabet"
        # Each build's defaults: the old filter, or --max-evalue 10.
        "$bin" search --query "$FIXTURE" --target "$idx" --ksize "$k" --alphabet "$alphabet" \
            --output "$OUT/$alphabet.k$k.$build.csv"
    done
    # Every pair, to show what each pair's lowest E-value is.
    "$NEW" search --query "$FIXTURE" --target "$OUT/$alphabet.k$k.new.db" --ksize "$k" \
        --alphabet "$alphabet" --max-evalue inf --output "$OUT/$alphabet.k$k.all.csv"
done

python3 - "$OUT" scripts/testdata/bcl2_25_pfam_domains.tsv <<'PY' | tee "$OUT/kept.tsv"
import csv, sys
out, pfam = sys.argv[1], sys.argv[2]
with open(pfam) as f:
    bcl2 = {r["accession"] for r in csv.DictReader(f, delimiter="\t") if r["pfam_id"] == "PF00452"}
assert len(bcl2) == 10, bcl2

def accession(name):
    return name.split("|")[1]

def kind(query, target):
    if "_shuffle" in target:
        return None if accession(target) == accession(query) else "decoy"
    both = accession(query) in bcl2 and accession(target) in bcl2
    return "bcl2_family" if both else "other_real"

totals = {"bcl2_family": 90, "other_real": 510, "decoy": 12_000}
print("alphabet\tk\tfilter\tbcl2_family\tother_real\tdecoy")
for alphabet, k in [("hp_lehninger2", 15), ("gbmr4", 10), ("protein20", 5)]:
    for build, label in [("old", "release 0.6.0 (Poisson)"), ("new", "E <= 10"), ("all", "every pair")]:
        pairs = set()
        with open(f"{out}/{alphabet}.k{k}.{build}.csv") as f:
            for row in csv.DictReader(f):
                pairs.add((row["query_name"], row["target_name"]))
        counts = {key: 0 for key in totals}
        for q, t in pairs:
            key = kind(q, t)
            if key:
                counts[key] += 1
        print(alphabet, k, label, *(f"{counts[key]} of {totals[key]}" for key in totals), sep="\t")
PY
git worktree remove --force "$OLD_SRC"
