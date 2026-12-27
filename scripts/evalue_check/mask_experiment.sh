#!/bin/bash
#SBATCH --job-name=mask-experiment
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=4G
#SBATCH --time=01:30:00
#SBATCH --array=0-3
#SBATCH --output=mask_experiment_%x_%A_%a.log
# Does masking low-complexity segments before the search let the rule region-scaled pass?
# Four options, one array task each, through run_checks.sbatch:
#   0 A  --pr-same-from region-length-scaled             (the default; the tables call it default)
#   1 B  --pr-same-from region-scaled                    (region-scaled)
#   2 C  --pr-same-from region-scaled --seg-mask         (region-scaled with mask)
#   3 D  --pr-same-from region-length-scaled --seg-mask  (default with mask)
# Submit from anywhere on Sherlock:
#   BIN=<kmerseek binary> SHARED=<folder made by setup.sbatch> OUT=<folder> \
#   ALPHABET=hp_lehninger2 KSIZE=15 DATABASES="ecoli ecoli.random_db" sbatch mask_experiment.sh
# Writes OUT/A, OUT/B, OUT/C and OUT/D.
#
# The index is built with --ka-queries 0, so it stores no fit and every search makes its own,
# with its own rule and mask. A search of such an index extends regions only when told to, so
# the mismatch penalty and the give-up margin are given here at their default values, 2 and 8.
set -euo pipefail

: "${BIN:?}" "${SHARED:?}" "${OUT:?}" "${ALPHABET:?}" "${KSIZE:?}" "${DATABASES:?}"
options=(A B C D)
rules=(region-length-scaled region-scaled region-scaled region-length-scaled)
masks=("" "" "--seg-mask" "--seg-mask")
states=(off off on on)
i=${SLURM_ARRAY_TASK_ID:?submit as an array}
out=$OUT/${options[i]}

mkdir -p "$OUT"
OUT=$out INDEX_ARGS="--ka-queries 0" \
SEARCH_ARGS="--extend-mismatch-penalty 2 --extend-xdrop 8 --pr-same-from ${rules[i]} ${masks[i]}" \
    bash "$SHARED/scripts/run_checks.sbatch"

# Every index must hold no fit, and every search must have made one with this rule and mask.
for log in "$out"/*.index.log; do
    grep -q "Skipping the Karlin-Altschul fit" "$log" || { echo "$log stored a fit" >&2; exit 1; }
done
for log in "$out"/*.on.*.log; do
    grep -qF "Pr(same class) from: ${rules[i]}; SEG mask: ${states[i]}" "$log" \
        && grep -q "Karlin-Altschul: K .*fitted now" "$log" \
        || { echo "$log: wrong rule or mask, or no fit" >&2; exit 1; }
done
echo "option ${options[i]}: every index stores no fit, every search made its own"
