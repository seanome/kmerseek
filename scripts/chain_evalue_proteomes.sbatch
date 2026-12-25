#!/bin/bash
#SBATCH --job-name=chain-evalue-proteomes
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=chain_evalue_proteomes_%x_%A_%a.log
# Whole proteomes for the change to one database size: the build before it, whose chains use
# the number of targets times the target's length, against this branch, whose chains use all the
# database's residues, as single regions do.
#   ecoli_shuffled.yeast   every hit is chance
#   yeast_shuffled.ecoli   every hit is chance
#   ecoli.yeast            real pairs
# A shuffle keeps its protein's counts of adjacent residue pairs, and is only searched against
# the other species, so it never meets the protein it was made from.
# Run from the repository root:
#   OUT=<folder> QFO=<folder> sbatch scripts/chain_evalue_proteomes.sbatch build
#   OUT=<folder> QFO=<folder> sbatch --time=03:00:00 --array=0-6 scripts/chain_evalue_proteomes.sbatch search
# Array tasks: 0-2 hp_lehninger2 k15 and 3-5 gbmr4 k10, one for each search above in that order;
# 6 protein20 k5, all three.
# Each CSV keeps the columns the scoring reads. The searches without chaining are compared whole,
# byte for byte, before that, and the job stops if the two builds differ. With all queries the
# longest task ran 1 h 35 min, so the search needs more than the one hour set above.
# N_QUERIES=100 takes that many queries, spread evenly over each proteome (default: all).
# Then score the CSVs, with the same N_QUERIES (0 for all):
#   python scripts/score_proteome_chains.py $OUT <E. coli FASTA> <yeast FASTA> <N_QUERIES>
# STAGE all (no argument) builds and then searches the three alphabets in one job, for sizing.
set -euo pipefail

STAGE=${1:-all}
OUT=${OUT:?Set OUT to the folder the results go in}
QFO=${QFO:?Set QFO to the folder with Bacteria/ and Eukaryota/ of the QfO 2020_04 proteomes}
N_QUERIES=${N_QUERIES:-0}
OLD_SHA=4d0e487116d094282d1a6b47672fbabcfb3931c7  # PR 185, the build before this change
module load system git/2.45.1 python/3.12.1 rust/1.90.0 llvm/17.0.6 cmake/3.31.4 gcc/14.2.0
WORK=$L_SCRATCH_JOB
mkdir -p "$OUT/bin"

build() {
    local llvm=/share/software/user/open/llvm/17.0.6
    CPATH=$(printf '%s' "${CPATH:-}" | tr ':' '\n' | { grep -v "^$llvm" || true; } | paste -sd: -)
    export CPATH LIBCLANG_PATH=$llvm/lib CC=gcc CXX=g++ CARGO_HOME=$SCRATCH/.cargo
    export CARGO_BUILD_JOBS=$((SLURM_CPUS_PER_TASK / 2))
    git diff --quiet HEAD -- || { echo "uncommitted changes: commit them first" >&2; exit 1; }
    local new_sha name sha pid pids=()
    new_sha=$(git rev-parse HEAD)
    git fetch -q origin "$OLD_SHA"
    printf 'new=%s\nold=%s\n' "$new_sha" "$OLD_SHA" > "$OUT/commits.txt"
    for name in old new; do
        sha=$OLD_SHA
        [[ $name == new ]] && sha=$new_sha
        mkdir -p "$WORK/$name"
        git archive "$sha" | tar -x -C "$WORK/$name"
        (cd "$WORK/$name" && cargo build --release --bin kmerseek \
            && cp target/release/kmerseek "$OUT/bin/kmerseek_$name") &
        pids+=($!)
    done
    for pid in "${pids[@]}"; do wait "$pid"; done
}

queries() {
    python3 shuffle_fasta_2mer.py "$1" -n 1 --seed 1 -o "$WORK/$2_shuffled.fasta"
    cp "$1" "$WORK/$2.fasta"
    python3 - "$N_QUERIES" "$WORK/$2.fasta" "$WORK/$2_shuffled.fasta" <<'PY'
import sys
n = int(sys.argv[1])
for path in sys.argv[2:]:
    records = [r.rstrip("\n") + "\n" for r in ("\n" + open(path).read()).split("\n>")[1:]]
    if n:
        records = [records[i * len(records) // n] for i in range(n)]
    with open(path.replace(".fasta", ".queries.fasta"), "w") as out:
        out.writelines(">" + r for r in records)
    print(path, len(records), "queries")
PY
}

# Keeps the columns of one search CSV that score_proteome_chains.py reads.
keep_columns() {
    python3 - "$1" "$2" <<'PY'
import csv, sys
KEEP = ("query_name", "target_name", "region_start", "region_end", "target_start",
        "target_end", "region_n_chained", "region_evalue", "region_evalue_source")
with open(sys.argv[1], newline="") as f, open(sys.argv[2], "w", newline="") as out:
    reader = csv.reader(f)
    header = next(reader, None)
    if header:  # a search with no hits writes nothing
        at = [header.index(c) for c in KEEP]
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(KEEP)
        writer.writerows([row[i] for i in at] for row in reader)
PY
}

# Searches with one alphabet: search_alphabet <alphabet> <k> <query:target>...
search_alphabet() {
    local alphabet=$1 k=$2 target query build mode name gap shift_ csv full
    shift 2
    for target in $(printf '%s\n' "${@#*:}" | sort -u); do
        /usr/bin/time -v -o "$OUT/time.$alphabet.index.$target.txt" \
            "$OUT/bin/kmerseek_new" index --input "$WORK/$target.fasta" \
            --output "$WORK/$alphabet.$target.db" --ksize "$k" --alphabet "$alphabet"
    done
    for query in "$@"; do
        target=${query#*:}
        query=${query%:*}
        for mode in nochain:0:0 chain30:30:10 chain100:100:50; do
            IFS=: read -r name gap shift_ <<< "$mode"
            for build in old new; do
                csv=$OUT/$alphabet.k$k.$query.$target.$build.$name.csv
                full=$WORK/full.$build.csv
                /usr/bin/time -v -o "$OUT/time.$alphabet.$query.$target.$build.$name.txt" \
                    "$OUT/bin/kmerseek_$build" search --query "$WORK/$query.queries.fasta" \
                    --target "$WORK/$alphabet.$target.db" --ksize "$k" --alphabet "$alphabet" \
                    --chain-max-gap "$gap" --chain-max-shift "$shift_" --output "$full"
                keep_columns "$full" "$csv"
            done
            if [[ $name == nochain ]]; then
                cmp "$WORK/full.old.csv" "$WORK/full.new.csv"
                echo "$alphabet $query $target: byte-identical without chaining"
            fi
            rm -f "$WORK"/full.{old,new}.csv
        done
    done
}

SEARCHES=(ecoli_shuffled:yeast yeast_shuffled:ecoli ecoli:yeast)
export RAYON_NUM_THREADS=$SLURM_CPUS_PER_TASK
[[ $STAGE == build || $STAGE == all ]] && build
if [[ $STAGE == search || $STAGE == all ]]; then
    queries "$QFO/Bacteria/UP000000625_83333.fasta" ecoli
    queries "$QFO/Eukaryota/UP000002311_559292.fasta" yeast
fi
if [[ $STAGE == all ]]; then
    search_alphabet hp_lehninger2 15 "${SEARCHES[@]}"
    search_alphabet gbmr4 10 "${SEARCHES[@]}"
    search_alphabet protein20 5 "${SEARCHES[@]}"
elif [[ $STAGE == search ]]; then
    task=${SLURM_ARRAY_TASK_ID:?use --array=0-6}
    case $task in
        [0-2]) search_alphabet hp_lehninger2 15 "${SEARCHES[task]}" ;;
        [3-5]) search_alphabet gbmr4 10 "${SEARCHES[task - 3]}" ;;
        6) search_alphabet protein20 5 "${SEARCHES[@]}" ;;
        *) echo "no array task $task" >&2; exit 1 ;;
    esac
fi
echo "finished $STAGE"
