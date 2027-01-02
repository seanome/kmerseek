#!/bin/bash
#SBATCH --job-name=ecoli-yeast-protein20-k5-6-7
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=12G
#SBATCH --time=02:00:00
# protein20 at k = 5, 6 and 7, E. coli against yeast, with the setting used at k = 4, so that only k
# differs. Each k takes about 6 minutes. Scores go to ecoli_yeast_protein20_kN/scores. Needs the
# MMseqs2 and DIAMOND hits of submit_ecoli_yeast.sh. Submit from this folder:
#   ROOT=<evalue_check folder> sbatch --output="$ROOT/logs/%x_%j.log" run_ecoli_yeast_protein20.sbatch
set -euo pipefail
: "${ROOT:?}"
LIST=$L_SCRATCH_JOB/list
for k in 5 6 7; do printf 'protein20\t%s\tregion-length-scaled\tclosed-form\n' "$k"; done > "$LIST"
export ROOT LIST RUNS=ecoli_yeast_protein20_kKSIZE SPECIES=ecoli_yeast NAME=kmerseek.combined2 MASKS=plain
export DATABASES="ecoli yeast yeast.random_db"
for line in 1 2 3; do SLURM_ARRAY_TASK_ID=$line bash run_combined.sbatch; done
module load python/3.12.1
for k in 5 6 7; do
    runs=$ROOT/ecoli_yeast_protein20_k$k
    python3 ecoli_yeast.py score "$runs/ecoli_yeast" "$ROOT/shared" "$ROOT/ecoli_yeast_min_k/other_tools" "$runs/scores"
done
