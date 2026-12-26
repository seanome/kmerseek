#!/bin/bash
#SBATCH --job-name=gbmr7
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --partition=normal
set -euo pipefail
module load python/3.12.1 gcc/14.2.0
export RAYON_NUM_THREADS=$SLURM_CPUS_PER_TASK
root=$PWD
out=$root/gbmr7-$SLURM_JOB_ID
mkdir "$out"
bin=$SCRATCH/evalue_check/shared/bin/kmerseek.before
test "$(cat "$bin.commit")" = 84cda781b2d3db4ad26f0b317b39bc07ed7b461f
cd "$L_SCRATCH_JOB"
common=(--alphabet gbmr7 --ksize 10)
for db in 194 195; do
    sha256sum "$root/$db"/ecoli_random*.fasta >> "$out/inputs.sha256"
    "$bin" index "${common[@]}" --input "$root/$db/ecoli_random.fasta" --output "$db.db" \
        --ka-survival-out "$out/$db.csv" > "$out/$db.index.log" 2>&1
done
for q in 194 195; do
    query=$root/$q/ecoli_random.sub8.fasta
    for db in 194 195; do
        for fit in 194 195; do
            stem=q$q.db$db.fit$fit
            read -r k r < <(python3 -c 'import csv,sys; row=next(csv.DictReader(open(sys.argv[1]))); print(row["k"],row["r_database"])' "$out/$fit.csv")
            "$bin" search "${common[@]}" --query "$query" --target "$db.db" \
                --extend-mismatch-penalty 2 --extend-xdrop 8 --pr-same-from region-length-scaled \
                --ka-k "$k" --ka-r-database "$r" --min-shared-kmers 2 \
                --max-evalue 100 --chain-max-gap 0 --chain-max-shift 0 \
                --output "$stem.csv" > "$out/$stem.log" 2>&1
            python3 "$root/found_over_expected.py" "$query" "$stem.csv" > "$out/$stem.counts"
        done
    done
done
