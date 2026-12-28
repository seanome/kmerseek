#!/bin/bash
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=../logs/%x_%j.log
# score_both.sbatch LIST: at_each_score.py on both sides of every alphabet and size of LIST.
# The before side is a folder of links to the runs PR 198 made; at_each_score.py leaves out
# those not finished yet. combined_human_k_mem64 holds the reruns of settings that ran out of memory
# in combined_human_k, so it comes later in the list and its links win.
# before_joined holds links that put together one setting whose searches finished in two folders.
set -euo pipefail
E=$ROOT/evalue-3-fit-stability; name=$(basename "$1" .txt)
links=$E/links/$name.$SLURM_JOB_ID
while read -r a k _; do
    mkdir -p "$links/before_k$k/ecoli" "$links/after_k$k/ecoli"
    for d in combined_human_k combined_human_k_mem64 combined_swissprot_k combined_range_k$k combined_uniref50_k evalue-3-fit-stability/before_extra/k$k evalue-3-fit-stability/before_joined/k$k; do
        for s in "$ROOT/$d/ecoli/$a".*.fitted.*; do
            [[ -e $s ]] && grep -qx "KSIZE=$k" "$s/settings.txt" || continue
            ln -sfn "$s" "$links/before_k$k/ecoli/"
        done
    done
    for s in "$E/fit_from/k$k/ecoli/$a".*; do [[ ! -e $s ]] || ln -sfn "$s" "$links/after_k$k/ecoli/"; done
done < "$1"
mkdir -p "$E/scores/$name"
for d in "$links"/*/; do
    n=$(basename "$d")
    RUNS=${d#"$ROOT/"} RESULT=$E/scores/$name/$n.tsv bash run_at_each_score.sbatch || echo "failed: $n"
    rm -rf "${L_SCRATCH_JOB:?}"/*
done
echo finished both
