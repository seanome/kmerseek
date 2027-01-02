#!/bin/bash
#SBATCH --job-name=evalue-other-tools
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=%x_%j.log
# MMseqs2 and DIAMOND on the chance queries of run_checks.sbatch, E. coli database. Submit from
# the folder with the scripts:   ROOT=<evalue_check folder> sbatch run_other_tools.sbatch
# "usual" searches make a fast first pass at the highest sensitivity; "every pair" aligns every
# query to every protein; "plain" also switches off masking and the correction for composition.
set -euo pipefail
: "${ROOT:?}"
module load python/3.12.1 biology diamond/2.1.23 mmseqs2/18-8cc5c
Q=$ROOT/shared/queries W=$L_SCRATCH_JOB T=$SLURM_CPUS_PER_TASK
OUT=${RESULT:-other_tools_ecoli.tsv}
diamond version; mmseqs version
for name in ecoli ecoli.random_db ecoli.sub8.random yeast.sub8.shuffled yeast.sub8.reversed ecoli.sub8.shuffled; do
    python3 other_tools.py number "$Q/$name.fasta" "$W/$name.fa"
done
for db in ecoli ecoli.random_db; do diamond makedb --quiet --in "$W/$db.fa" -d "$W/$db"; done

run() {  # SETTING QUERIES DB
    local q=$W/$2.fa hits=$W/hits.tsv
    rm -rf "$hits" "$W/tmp"
    local dmnd=(diamond blastp --quiet -p "$T" -q "$q" -d "$W/$3" -o "$hits" -e 100 -k0 --outfmt 6 qseqid sseqid evalue)
    local mm=(mmseqs easy-search "$q" "$W/$3.fa" "$hits" "$W/tmp" -v 1 --threads "$T" -e 100 --max-seqs 10000 --format-output "query,target,evalue")
    case $1 in
        diamond_usual) "${dmnd[@]}" --ultra-sensitive ;;
        diamond_every_pair) "${dmnd[@]}" --swipe ;;
        diamond_every_pair_plain) "${dmnd[@]}" --swipe --masking 0 --comp-based-stats 0 ;;
        mmseqs_usual) "${mm[@]}" -s 7.5 ;;
        mmseqs_every_pair) "${mm[@]}" --prefilter-mode 2 ;;
        mmseqs_every_pair_plain) "${mm[@]}" --prefilter-mode 2 --mask 0 --comp-bias-corr 0 ;;
    esac
    echo "$1 $2: $(wc -l < "$hits") lines, $SECONDS s"
}
python3 other_tools.py header > "$OUT"
for setting in {diamond,mmseqs}_{usual,every_pair,every_pair_plain}; do
    while IFS=, read -r kind queries db source; do
        run "$setting" "$queries" "$db"
        python3 other_tools.py count "$setting" "$kind" "$W/hits.tsv" "$Q/$queries.fasta" \
            "$Q/$db.fasta" ${source:+"$Q/$source.fasta"} >> "$OUT"
    done <<'SETS'
random on random,ecoli.sub8.random,ecoli.random_db,
shuffled yeast,yeast.sub8.shuffled,ecoli,
reversed yeast,yeast.sub8.reversed,ecoli,
shuffled E. coli,ecoli.sub8.shuffled,ecoli,ecoli.sub8
SETS
done
echo finished
