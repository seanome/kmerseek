#!/bin/bash
#SBATCH --job-name=ecoli-yeast-other-tools
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=02:00:00
# MMseqs2 and DIAMOND on the real proteins of both directions, with the options of "usual" in
# run_other_tools.sbatch. submit_ecoli_yeast.sh submits this.
set -euo pipefail
: "${ROOT:?}" "${RUNS:?}" "${L_SCRATCH_JOB:?}"
module load python/3.12.1 biology diamond/2.1.23 mmseqs2/18-8cc5c
Q=$ROOT/shared/queries W=$L_SCRATCH_JOB T=$SLURM_CPUS_PER_TASK OUT=$ROOT/$RUNS/other_tools
mkdir -p "$OUT"
for name in ecoli yeast ecoli.sub8 yeast.sub8; do
    python3 other_tools.py number "$Q/$name.fasta" "$W/$name.fa"
done
for pair in "yeast ecoli" "ecoli yeast"; do
    read -r q db <<< "$pair"
    diamond makedb --quiet --in "$W/$db.fa" -d "$W/$db"
    diamond blastp --quiet -p "$T" -q "$W/$q.sub8.fa" -d "$W/$db" -o "$W/diamond.$q.on.$db.tsv" \
        -e 100 -k0 --outfmt 6 qseqid sseqid evalue --ultra-sensitive
    mmseqs easy-search "$W/$q.sub8.fa" "$W/$db.fa" "$W/mmseqs2.$q.on.$db.tsv" "$W/mmseqs.$q.work" \
        -v 1 --threads "$T" -e 100 --max-seqs 10000 --format-output "query,target,evalue" -s 7.5
    for tool in diamond mmseqs2; do
        cat "$W/$tool.$q.on.$db.tsv" > "$OUT/$tool.$q.on.$db.tsv"
        wc -l "$OUT/$tool.$q.on.$db.tsv"
    done
done
echo finished
