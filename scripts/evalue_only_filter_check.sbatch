#!/bin/bash
#SBATCH --job-name=evalue-only-filter
#SBATCH --account=ayeletv
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:30:00
#SBATCH --output=evalue_only_filter_%j.log
# Which pairs the search keeps under the Poisson filter (whole-protein Poisson p < 0.05 or
# best region Poisson score > 1.3), as in commit 7fc7174 of release-0.6.0 just before
# PR 179, and under this branch's --max-evalue 10.
# Queries: the 25 BCL-2-like proteins of the test fixture. Targets: the same 25 plus their
# 500 dipeptide shuffles (20 each, scripts/shuffle_fasta_2mer.py --seed 1). A query's own
# 20 shuffles are left out, as in README "One cutoff across alphabets". Each kept pair is
# counted as one of:
#   bcl2_family  both proteins hold a Pfam Bcl-2 domain (PF00452): 10 proteins, 90 pairs
#   other_real   two fixture proteins, at least one without the Bcl-2 domain: 510 pairs
#   decoy        a shuffle of another fixture protein: 25 x 480 = 12,000 pairs
# Run from the repository root, on this branch:
#   sbatch scripts/evalue_only_filter_check.sbatch
# Writes evalue_only_filter/kept.tsv and prints it to the log.
set -euo pipefail

module load python/3.12.1 rust/1.90.0 llvm/17.0.6 cmake/3.31.4 gcc/14.2.0
LLVM_ROOT=/share/software/user/open/llvm/17.0.6
CPATH=$(printf '%s' "${CPATH:-}" | tr ':' '\n' | { grep -v "^$LLVM_ROOT" || true; } | paste -sd: -)
export CPATH LIBCLANG_PATH=$LLVM_ROOT/lib CC=gcc CXX=g++ CARGO_HOME=$SCRATCH/.cargo

OUT=$PWD/evalue_only_filter
command rm -rf "$OUT"
mkdir -p "$OUT"

# Two builds: this branch, and the fixed commit with the Poisson filter. A pinned commit,
# not the release branch, which holds the E-value filter once PR 179 merges.
OLD_COMMIT=7fc717401f1b08f7454641ded436677ac0b9efb8
cargo build --release --bin kmerseek
NEW=$PWD/target/release/kmerseek
git fetch -q origin olgabot/release-0.6.0
OLD_SRC=$OUT/poisson-filter
# A plain copy of that commit's files: Sherlock's default git (1.8) has no `git worktree`,
# and a copy inside $OUT goes away with the rm -rf above on the next run.
mkdir -p "$OLD_SRC"
git archive "$OLD_COMMIT" | tar -x -C "$OLD_SRC"
(cd "$OLD_SRC" && CARGO_TARGET_DIR=$OUT/target_old cargo build --release --bin kmerseek)
OLD=$OUT/target_old/release/kmerseek

FIXTURE=tests/testdata/fasta/bcl2_first25_uniprotkb_accession_O43236_OR_accession_2025_02_06.fasta.gz
DECOYS=tests/testdata/fasta/bcl2_25_shuffled_2mer_20x_seed1.fasta.gz
{ gzip -dc "$FIXTURE"; gzip -dc "$DECOYS"; } > "$OUT/targets.fasta"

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
    for build, label in [("old", "Poisson filter (7fc7174)"), ("new", "E <= 10"), ("all", "every pair")]:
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
