# batch.sh LIST: one job per line of LIST (ALPHABET KSIZE MINUTES GB), then score both sides
set -euo pipefail
export ROOT=$SCRATCH/evalue_check; E=$ROOT/evalue-3-fit-stability; cd $E/pr198
name=$(basename $1 .txt); ids=
export SEED_NAME=one-kmer  # what kmerseek.p3-combined-fit-from calls seed
while read -r a k min gb; do
    export ALPHABET=$a KSIZE=$k
    new=$(BIN=$ROOT/shared/bin/kmerseek.p3-combined-fit-from OUT=$E/fit_from/k$k/ecoli sbatch --parsable --job-name=p3-ff-$a-$k --time=$min --mem=${gb}G --output=$E/logs/%x_%j.log run_fit_from.sbatch < /dev/null)
    ids+=:$new
    if [[ $a.$k == protein20.5 ]]; then
        old=$(FIT_FROM=none BIN=$ROOT/shared/bin/kmerseek.combined2 OUT=$E/before_extra/k$k/ecoli sbatch --parsable --job-name=p3-before-$a-$k --time=$min --mem=${gb}G --output=$E/logs/%x_%j.log run_fit_from.sbatch < /dev/null)
        ids+=:$old
    fi
done < $1
echo "jobs $ids"
sbatch --wait --dependency=afterany$ids --job-name=p3-ff-score-$name score_both.sbatch $1 || true
sacct -X -n -P -j $(echo ${ids#:} | tr : ,) -o JobID,JobName%40,State,Elapsed,ExitCode
wc -l $E/scores/$name/*.tsv; tail -n 1 $E/logs/p3-ff-score-${name}_*.log; echo batch done
