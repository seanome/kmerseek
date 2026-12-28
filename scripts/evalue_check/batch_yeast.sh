# batch_yeast.sh LIST: one job per line of yeast_settings.txt that has no scores yet, then wait
set -euo pipefail
export ROOT=$SCRATCH/evalue_check; E=$ROOT/evalue-3-fit-stability; cd $E/pr198
export BIN=$ROOT/shared/bin/kmerseek.p3-combined-fit-from OUT=$E/yeast; ids=
export SEED_NAME=one-kmer  # what this build calls seed; older scores have it in their file names
while read -r a k rules masks min gb; do
    [[ $a != "#"* && ! -e $OUT/scores/seed_k$k.$a.tsv && ! -e $OUT/scores/one-kmer_k$k.$a.tsv ]] || continue
    export ALPHABET=$a KSIZE=$k RULES=$rules MASKS=$masks
    ids+=:$(sbatch --parsable --job-name=p3-yeast-$a-$k --time=$min --mem=${gb}G --output=$E/logs/%x_%j.log run_yeast.sbatch < /dev/null)
done < $1
echo "jobs $ids"
sbatch --wait --dependency=afterany$ids --job-name=p3-yeast-wait --time=2 --mem=100M --output=$E/logs/%x_%j.log --wrap=true || true
sacct -X -n -P -j $(echo ${ids#:} | tr : ,) -o JobID,JobName%40,State,Elapsed,ExitCode
wc -l $OUT/scores/*.tsv; echo batch done
