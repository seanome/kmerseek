#!/bin/bash
# Run inside an attended Slurm allocation. All index I/O is node-local.
set -euo pipefail
INPUT=${1:?directory containing inputs.tar.gz}
OUT="$INPUT/result_${SLURM_JOB_ID:?Run inside Slurm}"
JOB="$L_SCRATCH_JOB/release-evalue-comparison"
mkdir -p "$OUT" "$JOB"
export APPTAINER_CACHEDIR="$JOB/cache" APPTAINER_TMPDIR="$JOB/tmp"
mkdir "$APPTAINER_CACHEDIR" "$APPTAINER_TMPDIR"
export APPTAINERENV_RAYON_NUM_THREADS="$SLURM_CPUS_PER_TASK"
tar -xzf "$INPUT/inputs.tar.gz" -C "$JOB"
exec > >(tee "$OUT/run.log") 2>&1
printf 'job=%s\ncpus=%s\n' "$SLURM_JOB_ID" "$SLURM_CPUS_PER_TASK" > "$OUT/job.txt"
cp "$JOB/inputs/sha256.json" "$OUT/input-sha256.json"
for spec in 0.5.0:a88de06c0e0e7d8028cf0b029a26179b2bad094c0940e650fe34613613aa3f2e 0.6.0:9f804041d62c3b5663b6b7fcb6b2ed62d21c0c18a53c1f186466028f9aecb8d6; do
    version=${spec%%:*}; digest=${spec#*:}
    image="docker://olgabot/kmerseek@sha256:$digest"
    echo "$version $image" >> "$OUT/images.txt"
    apptainer pull "$JOB/$version.sif" "$image"
    apptainer inspect --json "$JOB/$version.sif" > "$OUT/$version.image.json"
    ks() { apptainer exec --cleanenv --bind "$JOB:/work" --pwd /work "$JOB/$version.sif" /usr/local/bin/kmerseek "$@"; }
    ks --version | tee "$OUT/$version.version.txt"
    grep -Fx "kmerseek $version" "$OUT/$version.version.txt"
    ks search --help > "$OUT/$version.search-help.txt"
    ks index --help > "$OUT/$version.index-help.txt"
    filters=(--min-shared-kmers 0)
    if [[ $version == 0.5.0 ]]; then filters+=(--max-query-pvalue 1 --min-region-score 0); else filters+=(--max-evalue inf); fi
    for spec in hp_lehninger2:15 gbmr4:10 protein20:5; do
        alphabet=${spec%:*}; k=${spec#*:}
        db="bcl.$version.$alphabet.db"
        ks index --input inputs/bcl_targets.fasta --output "$db" --alphabet "$alphabet" --ksize "$k" --ka-survival-out "bcl.$version.$alphabet.fit.csv"
        for mode in exact extended; do
            extension=()
            if [[ $mode == exact ]]; then extension=(--extend-mismatch-penalty 0); fi
            for mask in none seg; do
                masking=(); if [[ $mask == seg ]]; then masking=(--seg-mask); fi
                prefix="bcl.$version.$alphabet.$mode.$mask"
                ks search --query inputs/bcl_queries.fasta --target "$db" --alphabet "$alphabet" --ksize "$k" "${filters[@]}" ${extension[@]+"${extension[@]}"} ${masking[@]+"${masking[@]}"} --output "$prefix.csv" 2> "$OUT/$prefix.log"
                gzip -c "$JOB/$prefix.csv" > "$OUT/$prefix.csv.gz"
            done
        done
        if [[ -f "$JOB/bcl.$version.$alphabet.fit.csv" ]]; then cp "$JOB/bcl.$version.$alphabet.fit.csv" "$OUT/"; fi
    done
    # Two historical low-complexity examples; fixed extension parameters isolate scoring.
    for mask in none seg homopolymer; do
        db="repeat.$version.$mask.db"
        index_mask=(); search_mask=()
        if [[ $mask == homopolymer ]]; then index_mask=(--remove-low-complexity); fi
        if [[ $mask == seg ]]; then search_mask=(--seg-mask); fi
        ks index --input inputs/repeat_targets.fasta --output "$db" --alphabet hp_lehninger2 --ksize 19 --ka-queries 0 ${index_mask[@]+"${index_mask[@]}"}
        for mode in exact extended; do
            extension=(--extend-mismatch-penalty 0)
            if [[ $mode == extended ]]; then extension=(--extend-mismatch-penalty 2 --extend-xdrop 8 --ka-k 0.0008 --ka-r-database 0.738); fi
            prefix="repeat.$version.hp_lehninger2.$mode.$mask"
            ks search --query inputs/repeat_queries.fasta --target "$db" --alphabet hp_lehninger2 --ksize 19 "${filters[@]}" ${extension[@]+"${extension[@]}"} ${search_mask[@]+"${search_mask[@]}"} --output "$prefix.csv" 2> "$OUT/$prefix.log"
            gzip -c "$JOB/$prefix.csv" > "$OUT/$prefix.csv.gz"
        done
    done
done
echo 'ALL COMPARISONS COMPLETE' | tee "$OUT/complete.txt"
