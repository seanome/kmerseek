#!/bin/bash
#SBATCH --job-name=null-check-proteomes
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=null_check_proteomes_%A_%a.log
# Do shuffled queries find fewer chance pairs than expected because kmerseek fits its E-values on
# real sequences? This repeats two searches of scripts/chain_evalue_proteomes.sbatch, without
# chaining, on indexes whose E-values are fitted on shuffled sequences
# (--ka-null shuffled-dipeptide) instead of the default, real ones.
#   ecoli_shuffled.yeast   every hit is chance
#   yeast_shuffled.ecoli   every hit is chance
# It uses the build and the queries of that run: $OUT/bin/kmerseek_new, every protein, the same
# shuffle. It writes nothing into $OUT. OUT_NULL must be new or empty.
# Run from the repository root:
#   OUT=<that run's folder> QFO=<folder> OUT_NULL=<new folder> \
#       sbatch --array=0-2 scripts/null_check_proteomes.sbatch
# Array tasks: 0 hp_lehninger2 k15, 1 gbmr4 k10, 2 protein20 k5.
# A task stops if an index did not store the fit, or if a search did not use it: kmerseek would
# otherwise fit on real sequences and the search would repeat the default.
# Then count the pairs:
#   python scripts/score_null_check.py $OUT $OUT_NULL <E. coli FASTA> <yeast FASTA>
set -euo pipefail

OUT=${OUT:?Set OUT to the folder of the chain_evalue_proteomes.sbatch run}
QFO=${QFO:?Set QFO to the folder with Bacteria/ and Eukaryota/ of the QfO 2020_04 proteomes}
OUT_NULL=${OUT_NULL:?Set OUT_NULL to a new, empty folder}
N_QUERIES=0  # all; `queries` reads it
module load system git/2.45.1 python/3.12.1 rust/1.90.0 llvm/17.0.6 cmake/3.31.4 gcc/14.2.0
WORK=$L_SCRATCH_JOB
export RAYON_NUM_THREADS=$SLURM_CPUS_PER_TASK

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

# Keeps the columns of one search CSV that score_null_check.py reads.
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

# Builds one index with the shuffled fit: index_target <alphabet> <k> <target>
index_target() {
    local log=$OUT_NULL/index.$1.$3.log
    /usr/bin/time -v -o "$OUT_NULL/time.$1.index.$3.txt" \
        "$OUT/bin/kmerseek_new" index --input "$WORK/$3.fasta" --output "$WORK/$1.$3.db" \
        --ksize "$2" --alphabet "$1" --ka-null shuffled-dipeptide 2> "$log"
    if ! grep -q "Stored in the index for" "$log" || grep -q "nothing stored" "$log"; then
        echo "$log: the shuffled fit was not stored" >&2
        exit 1
    fi
}

# Searches without chaining: search_target <alphabet> <k> <query> <target>
search_target() {
    local log=$OUT_NULL/search.$1.$3.$4.log
    /usr/bin/time -v -o "$OUT_NULL/time.$1.$3.$4.txt" \
        "$OUT/bin/kmerseek_new" search --query "$WORK/$3.queries.fasta" \
        --target "$WORK/$1.$4.db" --ksize "$2" --alphabet "$1" \
        --chain-max-gap 0 --chain-max-shift 0 --output "$WORK/full.csv" 2> "$log"
    # A default fit's line also holds "shuffled-dipeptide" (its reference slope), so look for the
    # sequences the line was fitted to.
    if ! grep -Eq "^ *Karlin-Altschul: K .*stored in the index: [0-9]+ shuffled-dipeptide queries" "$log"; then
        echo "$log: the search did not use the shuffled fit" >&2
        exit 1
    fi
    keep_columns "$WORK/full.csv" "$OUT_NULL/$1.k$2.$3.$4.shuffled_dipeptide.nochain.csv"
    rm -f "$WORK/full.csv"
}

SETTINGS=(hp_lehninger2:15 gbmr4:10 protein20:5)
task=${SLURM_ARRAY_TASK_ID:?use --array=0-2}
IFS=: read -r alphabet k <<< "${SETTINGS[task]}"
mkdir -p "$OUT_NULL"
if compgen -G "$OUT_NULL/*.$alphabet.*" > /dev/null || compgen -G "$OUT_NULL/$alphabet.*" > /dev/null; then
    echo "$OUT_NULL already holds files for $alphabet" >&2
    exit 1
fi
queries "$QFO/Bacteria/UP000000625_83333.fasta" ecoli
queries "$QFO/Eukaryota/UP000002311_559292.fasta" yeast
index_target "$alphabet" "$k" yeast
index_target "$alphabet" "$k" ecoli
search_target "$alphabet" "$k" ecoli_shuffled yeast
search_target "$alphabet" "$k" yeast_shuffled ecoli
echo "finished $alphabet"
