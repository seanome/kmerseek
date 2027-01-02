#!/bin/bash
#SBATCH --job-name=ecoli-yeast-score
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
# Scores every finished setting of submit_ecoli_yeast.sh and names the others in the log. It can be
# submitted by hand, from this folder, to see the settings that have finished so far:
#   ROOT=<evalue_check folder> RUNS=ecoli_yeast_min_k sbatch run_ecoli_yeast_score.sbatch
set -euo pipefail
: "${ROOT:?}" "${RUNS:?}"
module load python/3.12.1
python3 ecoli_yeast.py score "$ROOT/$RUNS/ecoli_yeast" "$ROOT/shared" "$ROOT/$RUNS/other_tools" "$ROOT/$RUNS/scores"
