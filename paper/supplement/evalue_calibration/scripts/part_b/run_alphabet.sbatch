#!/bin/bash
#SBATCH --job-name=supp-evalue
#SBATCH --partition=hns,normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:30:00
#SBATCH --output=%x_%A_%a.log
# The two searches of Part B for one line of a settings file.
#   WORK=<folder> COMMIT=<short commit> SETTINGS=<file> OUT=<new folder> FIT="default fit" \
#   [INDEX_ARGS="--flag x"] [MIN_SHARED=1] [RULE=pair] [RUNS=base] \
#   sbatch --array=1-22 run_alphabet.sbatch
# RULE names the chance match rate (index: --pr-same-from). RUNS=base leaves out the
# known-answer search. MIN_SHARED is the search's --min-shared-kmers.
# SETTINGS: alphabet and k-mer size, tab between them. WORK holds bin/, queries/ and scripts/.
# One index or search may take 60 minutes; then it is stopped and status.tsv says so.
# Indexes and hit files stay on the node's own disk, which Slurm empties when the job ends.
set -uo pipefail
: "${WORK:?}" "${COMMIT:?}" "${SETTINGS:?}" "${OUT:?}" "${FIT:?}"
RULE=${RULE:-region-length-scaled} MIN_SHARED=${MIN_SHARED:-2} RUNS=${RUNS:-base known}
read -ra index_args <<< "${INDEX_ARGS:-}"
[ "$RULE" = region-length-scaled ] || index_args+=(--pr-same-from "$RULE")
# Below, ${index_args[@]+...} because bash 4.2 calls an empty list unset under set -u.
IFS=$'\t' read -r A K < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SETTINGS")
BIN=$WORK/bin/kmerseek.$COMMIT
Q=$WORK/queries
out=$OUT/$A
tmp=$L_SCRATCH_JOB
module load python/3.12.1 gcc/14.2.0
export RAYON_NUM_THREADS=$SLURM_CPUS_PER_TASK
mkdir -p "$OUT"
mkdir "$out" || { echo "$out exists; give a new OUT" >&2; exit 1; }

# step NAME command...: run with the 60-minute limit; note exit status and seconds
step() {
    local name=$1 start=$SECONDS status; shift
    timeout 3600 "$@" 2> "$out/$name.log"
    status=$?
    printf '%s\t%s\t%s\n' "$name" "$status" $((SECONDS - start)) >> "$out/status.tsv"
    return $status
}
# measure RUN QUERIES DATABASE query_kind query_species database_name
measure() {
    local run=$1 q=$2 db=$3
    step "$run.index" "$BIN" index --input "$Q/$db.fasta" --output "$tmp/$db.db" \
        --alphabet "$A" --ksize "$K" ${index_args[@]+"${index_args[@]}"} || return
    step "$run.search" "$BIN" search --query "$Q/$q.fasta" --target "$tmp/$db.db" \
        --alphabet "$A" --ksize "$K" --min-shared-kmers "$MIN_SHARED" \
        --max-evalue 100 --chain-max-gap 0 --chain-max-shift 0 \
        --output "$tmp/$run.csv" || return
    step "$run.count" python3 "$WORK/scripts/found_over_expected.py" --hits "$tmp/$run.csv" \
        --queries "$Q/$q.fasta" "run=$run" "stem=$run.$A.$q.$db" "alphabet=$A" "k=$K" \
        "query_kind=$4" "query_species=$5" "query_subset=every 8th protein" "database=$6" \
        "rule=$RULE" "fit=$FIT" "min_shared_kmers=$MIN_SHARED" "max_evalue_kept=100" \
        "measured_on=$(date +%F)" "kmerseek_commit=$COMMIT" > "$out/$run.rows.csv"
    head -2 "$tmp/$run.csv" > "$out/$run.first_hit.csv"
}
[[ $RUNS == *base* ]] && measure base yeast_shuffled.sub8 ecoli "shuffled" yeast "E. coli"
[[ $RUNS == *known* ]] && measure known ecoli_random.sub8 ecoli_random "random" ecoli "random, E. coli composition"
cat "$out/status.tsv"
