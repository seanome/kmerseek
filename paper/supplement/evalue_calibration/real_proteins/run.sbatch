#!/bin/bash
#SBATCH --job-name=shuffit-real
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=01:30:00
#SBATCH --output=logs/%x_%A_%a.log
# One line of settings.tsv (alphabet, k, fit name, index flags): two indexes, five searches, counts.
#   cd <folder with bin/ queries/ scripts/ labels/ settings.tsv logs/> && sbatch --array=1-34 run.sbatch
set -euo pipefail
IFS=$'\t' read -r A K FIT FLAGS < <(sed -n "${SLURM_ARRAY_TASK_ID}p" settings.tsv)
read -ra flags <<< "${FLAGS:-}"
module load python/3.12.1 gcc/14.2.0
export RAYON_NUM_THREADS=$SLURM_CPUS_PER_TASK
BIN=$PWD/bin/kmerseek.3eb942c
out=$PWD/counts/$FIT.$A
mkdir -p counts
mkdir "$out"
tmp=$L_SCRATCH_JOB
for db in ecoli yeast; do
    "$BIN" index --input "queries/$db.fasta" --output "$tmp/$db.db" --alphabet "$A" --ksize "$K" \
        ${flags[@]+"${flags[@]}"} 2> "$out/index.$db.log"
done
# search QUERIES DATABASE [real]: real queries are split by shared annotation
search() {
    local q=$1 db=$2 labels=()
    "$BIN" search --query "queries/$q.fasta" --target "$tmp/$db.db" --alphabet "$A" --ksize "$K" \
        --min-shared-kmers 2 --max-evalue 100 --chain-max-gap 0 --chain-max-shift 0 \
        --output "$tmp/hits.csv" 2> "$out/search.$q.on.$db.log" ||
        { echo "search $q on $db" >> "$out/failed"; return 0; }
    if [ "${3:-}" = real ]; then
        labels=(--query-labels "labels/${q%%.*}.labels.tsv" --target-labels "labels/$db.labels.tsv"
                --database "queries/$db.fasta")
    fi
    python3 scripts/found_over_expected.py --hits "$tmp/hits.csv" --queries "queries/$q.fasta" \
        ${labels[@]+"${labels[@]}"} > "$out/$q.on.$db.tsv" 2> "$out/count.$q.on.$db.log" ||
        { echo "count $q on $db" >> "$out/failed"; rm -f "$out/$q.on.$db.tsv"; }
}
search yeast.sub8 ecoli real
search ecoli.sub8 yeast real
search yeast.sub8.reversed ecoli
search ecoli.sub8.reversed yeast
search yeast_shuffled.sub8 ecoli
touch "$out/done"
