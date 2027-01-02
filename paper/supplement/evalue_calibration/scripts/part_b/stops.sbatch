#!/bin/bash
#SBATCH --job-name=ka-stops
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --partition=normal
#SBATCH --array=0-10
set -euo pipefail
module load python/3.12.1 gcc/14.2.0
export RAYON_NUM_THREADS=$SLURM_CPUS_PER_TASK
bin=$SCRATCH/evalue_check/shared/bin/kmerseek.before
test "$(cat "$bin.commit")" = 84cda781b2d3db4ad26f0b317b39bc07ed7b461f
root=$PWD
task=$SLURM_ARRAY_TASK_ID
draws=("$task")
if ((task > 0)) && [[ ${1:-} != cys2 ]]; then draws+=("$((task+10))"); fi
if [[ ${1:-} == fresh ]]; then draws=("$((20+task))" "$((25+task))"); fi
for draw in "${draws[@]}"; do
    out=$root/stops-$SLURM_ARRAY_JOB_ID-$draw
    mkdir "$out" "$L_SCRATCH_JOB/$draw"
    cd "$L_SCRATCH_JOB/$draw"
    db=$root/ecoli.fasta
    if ((draw)); then
        python3 "$root/draw.py" "$db" "$draw" random.fa
        db=random.fa
    fi
    echo "$draw" > "$out/draw"
    sha256sum "$db" > "$out/hash"
    while IFS=, read -r a classes k rest; do
        if [[ $a == alphabet ]]; then continue; fi
        if [[ ${1:-} == cys2 ]]; then
            [[ $a == cys2 ]] || continue
        else
            [[ $a != cys2 ]] || continue
        fi
        echo "$(date -Iseconds) $a"
        "$bin" index --alphabet "$a" --ksize "$k" --input "$db" --output "$a.db" \
            --ka-survival-out "$out/$a.csv" > "$out/$a.log" 2>&1
        grep -Eq "fitted now:|nothing stored" "$out/$a.log" || exit 2
    done < "$root/alphabets.csv"
    if [[ ${1:-} == fresh ]]; then
        python3 "$root/fresh.py" "$out" "$root/alphabets.csv" > settings.tsv
        mkdir "$out/search"
        sha256sum random.fa > "$out/search/$draw.hash"
        while read -r a k method K r; do
            stem=$draw.$a.$method
            "$bin" search --alphabet "$a" --ksize "$k" --target "$a.db" \
                --query "$root/ecoli_random.sub8.fasta" --ka-k "$K" --ka-r-database "$r" \
                --extend-mismatch-penalty 2 --extend-xdrop 8 --pr-same-from region-length-scaled \
                --min-shared-kmers 2 --max-evalue 100 --chain-max-gap 0 --chain-max-shift 0 \
                --output "$stem.csv" > "$out/search/$stem.log" 2>&1
            python3 "$root/found_over_expected.py" "$root/ecoli_random.sub8.fasta" "$stem.csv" > "$out/search/$stem.counts"
        done < settings.tsv
    fi
done
