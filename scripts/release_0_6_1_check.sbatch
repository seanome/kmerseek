#!/bin/bash
#SBATCH --job-name=release-0.6.1-check
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=release_0_6_1_check_%j.log
# What 0.6.1 changes against 0.6.0. Queries: the 25 BCL-2-like proteins of the test
# fixture. Targets: the same 25 plus their 500 dipeptide shuffles (20 each). Each build
# indexes the targets itself and searches them three ways, every pair written
# (--max-evalue inf):
#   nochain    the defaults
#   chain30    --chain-max-gap 30 --chain-max-shift 10 (the analysis pipelines' setting)
#   chain100   --chain-max-gap 100 --chain-max-shift 50 (the gap and shift of
#              test_cli_chaining_never_drops_a_pair; its alphabet, k and fit differ)
# Expected: nochain CSVs byte-identical between builds; with chaining, 0.6.1 keeps every
# pair that its own nochain search keeps at E <= 10 and at E <= 1e-3.
# The job exits non-zero, after writing its files, when either does not hold.
# Run from the repository root, on the 0.6.1 branch:
#   sbatch scripts/release_0_6_1_check.sbatch
# Writes release_0_6_1_check_JOBID/summary.tsv and pairs.tsv and prints the summary.
set -euo pipefail

module load system git/2.45.1 python/3.12.1 rust/1.90.0 llvm/17.0.6 cmake/3.31.4 gcc/14.2.0
LLVM_ROOT=/share/software/user/open/llvm/17.0.6
CPATH=$(printf '%s' "${CPATH:-}" | tr ':' '\n' | { grep -v "^$LLVM_ROOT" || true; } | paste -sd: -)
export CPATH LIBCLANG_PATH=$LLVM_ROOT/lib CC=gcc CXX=g++ CARGO_HOME=$SCRATCH/.cargo
export CARGO_BUILD_JOBS=${SLURM_CPUS_PER_TASK:-4}
export RAYON_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
OUT=$PWD/release_0_6_1_check_${SLURM_JOB_ID:?Run this script with sbatch}
mkdir "$OUT"
OLD_SRC=$OUT/release-0.6.0
# Remove the 0.6.0 checkout and both builds (several GB) on every exit, failure included;
# the TSVs and the log stay.
cleanup() {
    git worktree remove --force "$OLD_SRC" 2>/dev/null || true
    rm -rf "$OUT"/*.db "$OUT/target_old" "$OUT/target_new"
}
trap cleanup EXIT

# The 0.6.1 build is the working tree, so it must be the commit recorded below.
git diff --quiet HEAD -- || { echo "uncommitted changes: commit them first" >&2; exit 1; }
CARGO_TARGET_DIR=$OUT/target_new cargo build --release --bin kmerseek
NEW=$OUT/target_new/release/kmerseek
OLD_SHA=7adb89aa9c011fbe3d2e28b052d59ab53cc590d2  # Merge PR 178: release 0.6.0
git fetch -q origin "$OLD_SHA"
printf "new=%s\nold=%s\n" "$(git rev-parse HEAD)" "$OLD_SHA" > "$OUT/commits.txt"
git worktree add -q --detach "$OLD_SRC" "$OLD_SHA"
(cd "$OLD_SRC" && CARGO_TARGET_DIR=$OUT/target_old cargo build --release --bin kmerseek)
OLD=$OUT/target_old/release/kmerseek
"$OLD" --version >> "$OUT/commits.txt"
"$NEW" --version >> "$OUT/commits.txt"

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
        for mode in nochain:0:0 chain30:30:10 chain100:100:50; do
            IFS=: read -r name gap shift <<< "$mode"
            "$bin" search --query "$FIXTURE" --target "$idx" --ksize "$k" \
                --alphabet "$alphabet" --max-evalue inf \
                --chain-max-gap "$gap" --chain-max-shift "$shift" \
                --output "$OUT/$alphabet.k$k.$build.$name.csv"
        done
    done
    if cmp -s "$OUT/$alphabet.k$k.old.nochain.csv" "$OUT/$alphabet.k$k.new.nochain.csv"; then
        echo -e "$alphabet\t$k\tnochain_identical\tyes" >> "$OUT/identical.tsv"
    else
        echo -e "$alphabet\t$k\tnochain_identical\tno" >> "$OUT/identical.tsv"
    fi
done

python3 - "$OUT" <<'PY'
import csv, math, sys
out = sys.argv[1]

def lowest(path):
    """{(query, target): (lowest region_evalue, n rows)}; an empty E-value is inf."""
    best = {}
    with open(path) as f:
        for row in csv.DictReader(f):
            key = (row["query_name"], row["target_name"])
            e = float(row["region_evalue"]) if row["region_evalue"] else math.inf
            old_e, n = best.get(key, (math.inf, 0))
            best[key] = (min(old_e, e), n + 1)
    return best

def kind(q, t):
    return "shuffle" if "_shuffle" in t else "real"

identical = {}
with open(f"{out}/identical.tsv") as f:
    for line in f:
        a, k, _, v = line.split()
        identical[(a, k)] = v

failures = []
summary = open(f"{out}/summary.tsv", "w")
pairs_out = open(f"{out}/pairs.tsv", "w")
cols = ["alphabet", "k", "mode", "kind", "pairs", "lowest_e_changed", "rows_changed",
        "kept_e10_old", "kept_e10_new", "kept_e1e-3_old", "kept_e1e-3_new",
        "nochain_kept_e10_dropped_by_new", "nochain_kept_e1e-3_dropped_by_new",
        "nochain_kept_e10_dropped_by_old", "nochain_kept_e1e-3_dropped_by_old"]
print("nochain CSVs identical:", identical)
print("\t".join(cols))
summary.write("\t".join(cols) + "\n")
pairs_out.write("alphabet\tk\tmode\tquery\ttarget\tkind\te_old\te_new\trows_old\trows_new\te_nochain\n")
for alphabet, k in [("hp_lehninger2", "15"), ("gbmr4", "10"), ("protein20", "5")]:
    base = f"{out}/{alphabet}.k{k}"
    # Each build's chained searches are compared with that build's own search without
    # chaining, so the dropped counts hold even if the two builds' nochain CSVs differ.
    plain_old, plain = lowest(f"{base}.old.nochain.csv"), lowest(f"{base}.new.nochain.csv")
    for mode in ["nochain", "chain30", "chain100"]:
        old, new = lowest(f"{base}.old.{mode}.csv"), lowest(f"{base}.new.{mode}.csv")
        for which in ["real", "shuffle"]:
            keys = {p for p in set(old) | set(new) | set(plain) | set(plain_old)
                    if kind(*p) == which}
            get = lambda d, p: d.get(p, (math.inf, 0))
            changed = [p for p in keys if get(old, p)[0] != get(new, p)[0]]
            rows = [p for p in keys if get(old, p)[1] != get(new, p)[1]]
            kept = lambda d, cap: sum(get(d, p)[0] <= cap for p in keys)
            dropped = lambda d, ref, cap: sum(get(ref, p)[0] <= cap < get(d, p)[0] for p in keys)
            vals = [alphabet, k, mode, which, len(keys), len(changed), len(rows),
                    kept(old, 10), kept(new, 10), kept(old, 1e-3), kept(new, 1e-3),
                    dropped(new, plain, 10), dropped(new, plain, 1e-3),
                    dropped(old, plain_old, 10), dropped(old, plain_old, 1e-3)]
            line = "\t".join(map(str, vals))
            print(line)
            summary.write(line + "\n")
            for p in sorted(set(changed) | set(rows)):
                pairs_out.write("\t".join(map(str, [alphabet, k, mode, *p, which,
                    get(old, p)[0], get(new, p)[0], get(old, p)[1], get(new, p)[1],
                    get(plain, p)[0]])) + "\n")
            if mode != "nochain" and (vals[11] or vals[12]):
                failures.append(f"{alphabet} k{k} {mode} {which}: 0.6.1 dropped "
                                f"{vals[11]} pairs at E <= 10 and {vals[12]} at E <= 1e-3 "
                                "that its search without chaining kept")
summary.close()
pairs_out.close()
failures += [f"{a} k{k}: nochain CSVs differ" for (a, k), v in identical.items() if v != "yes"]
# The files above are written either way; the job fails so its state shows the check failed.
if failures:
    print("CHECK FAILED:\n" + "\n".join(failures), file=sys.stderr)
    sys.exit(1)
print("check passed: nochain CSVs identical, no pair dropped by chaining")
PY
