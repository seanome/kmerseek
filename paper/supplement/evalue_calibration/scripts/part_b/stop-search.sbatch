#!/bin/bash
#SBATCH --job-name=stop-search
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --partition=normal
set -euo pipefail
module load python/3.12.1 gcc/14.2.0
export RAYON_NUM_THREADS=$SLURM_CPUS_PER_TASK
bin=$SCRATCH/evalue_check/shared/bin/kmerseek.before
test "$(cat "$bin.commit")" = 84cda781b2d3db4ad26f0b317b39bc07ed7b461f
root=$PWD
out=$root/check-$SLURM_JOB_ID
mkdir "$out"
cd "$L_SCRATCH_JOB"
while read -r draw a k method K r; do
    if [[ ${1:-} == repeat-search.tsv ]]; then
        if (( draw <= 10 && SLURM_ARRAY_TASK_ID != 1 )); then continue; fi
        if (( draw > 10 && SLURM_ARRAY_TASK_ID != 2 )); then continue; fi
    fi
    stem=$draw.$a.$method
    echo "$(date -Iseconds) $stem"
    db=$root/ecoli.fasta
    q=$root/yeast_shuffled.sub8.fasta
    if ((draw>=3)); then
        db=$PWD/db-$draw.fa
        q=$root/ecoli_random.sub8.fasta
        if [[ ! -f $db ]]; then
            python3 "$root/draw.py" "$root/ecoli.fasta" "$draw" "$db"
        fi
        sha256sum "$db" > "$out/$draw.hash"
    elif ((draw)); then
        db=$root/compare-gbmr7/$((193+draw))/ecoli_random.fasta
        q=$root/ecoli_random.sub8.fasta
    fi
    index=$draw.$a.db
    if [[ ! -d $index ]]; then
        "$bin" index --alphabet "$a" --ksize "$k" --input "$db" --output "$index" \
            --ka-queries 0 > "$out/$index.log" 2>&1
    fi
    "$bin" search --query "$q" --target "$index" --ksize "$k" --alphabet "$a" \
        --extend-mismatch-penalty 2 --extend-xdrop 8 --pr-same-from region-length-scaled \
        --ka-k "$K" --ka-r-database "$r" --min-shared-kmers 2 \
        --max-evalue 100 --chain-max-gap 0 --chain-max-shift 0 \
        --output "$stem.csv" > "$out/$stem.log" 2>&1
    python3 "$root/found_over_expected.py" "$q" "$stem.csv" > "$out/$stem.counts"
done < "$root/${1:-stop-search.tsv}"
