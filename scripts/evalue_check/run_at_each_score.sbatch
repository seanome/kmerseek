#!/bin/bash
#SBATCH --job-name=evalue-each-score
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=00:40:00
#SBATCH --output=%x_%j.log
# Runs at_each_score.py on every setting that run_combined.sbatch made. Submit from the folder
# with the scripts:   ROOT=<evalue_check folder> sbatch run_at_each_score.sbatch
# RUNS (default "combined") is the folder of runs, RESULT the table to write.
set -euo pipefail
: "${ROOT:?}"
RESULT=${RESULT:-at_each_score_ecoli.tsv}
module load python/3.12.1
# Searches of other settings may still be running. The last file of a finished setting is the
# packed table of hits on the random database.
: > "$L_SCRATCH_JOB/settings"
for folder in "$ROOT/${RUNS:-combined}"/ecoli/*/; do
    name=$(basename "$folder")
    if gzip -t "$folder/ecoli.sub8.random.on.ecoli.random_db.hits.csv.gz" 2> /dev/null; then
        echo "$name" >> "$L_SCRATCH_JOB/settings"
    else
        echo "not finished, left out: $name"
    fi
done
xargs -P 16 -I{} sh -c 'python3 at_each_score.py "$1/$3/ecoli" "$1/shared/queries" {} > "$2/{}.tsv"' \
    _ "$ROOT" "$L_SCRATCH_JOB" "${RUNS:-combined}" < "$L_SCRATCH_JOB/settings"
awk 'FNR > 1 || NR == 1' "$L_SCRATCH_JOB"/*.tsv > "$RESULT"
wc -l "$L_SCRATCH_JOB/settings" "$RESULT"
echo finished
