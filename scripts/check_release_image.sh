#!/bin/bash
set -euo pipefail
INPUT=${1:?input directory}
IMAGE=${2:?immutable Docker image reference}
VERSION=${3:?expected kmerseek version, e.g. 0.6.1}
COMMIT=${4:?expected source commit, 40 hex digits}
if [[ ! "$IMAGE" =~ ^docker://olgabot/kmerseek@sha256:[0-9a-f]{64}$ ]]; then
    echo 'Supply the commit-verified image by its immutable Docker digest' >&2
    exit 1
fi
module load devel python/3.12.1
OUT="$INPUT/result_${SLURM_JOB_ID:?Run inside Slurm}"
mkdir "$OUT"
JOB="$L_SCRATCH_JOB/kmerseek-release-check"
mkdir "$JOB"
export APPTAINER_CACHEDIR="$JOB/cache" APPTAINER_TMPDIR="$JOB/tmp"
mkdir "$APPTAINER_CACHEDIR" "$APPTAINER_TMPDIR"
export APPTAINERENV_RAYON_NUM_THREADS="$SLURM_CPUS_PER_TASK"
tar -xzf "$INPUT/inputs.tar.gz" -C "$JOB"
exec > >(tee "$OUT/check.log") 2>&1
printf 'expected_source_commit=%s\nimage=%s\njob=%s\n' "$COMMIT" "$IMAGE" "$SLURM_JOB_ID" | tee "$OUT/provenance.txt"
apptainer pull "$JOB/kmerseek.sif" "$IMAGE"
apptainer inspect --json "$JOB/kmerseek.sif" | tee "$OUT/image-metadata.json" > "$JOB/image-metadata.json"
ks() { apptainer exec --cleanenv --bind "$JOB:/work" --pwd /work "$JOB/kmerseek.sif" /usr/local/bin/kmerseek "$@"; }
ks --version | tee "$OUT/version.txt"
grep -Fx "kmerseek $VERSION" "$OUT/version.txt"
ks search --help > "$OUT/search-help.txt"
ks index --help > "$OUT/index-help.txt"
FIXTURE=tests/testdata/fasta/bcl2_first25_uniprotkb_accession_O43236_OR_accession_2025_02_06.fasta.gz
QUERY=tests/testdata/fasta/ced9.fasta
for spec in hp_lehninger2:12 gbmr4:10 protein20:5; do
    alphabet=${spec%:*}; k=${spec#*:}
    ks index --input "$FIXTURE" --output "$alphabet.db" --alphabet "$alphabet" --ksize "$k"
    ks search --query "$FIXTURE" --target "$alphabet.db" --alphabet "$alphabet" --ksize "$k" --output "$alphabet.default.csv"
    ks search --query "$FIXTURE" --target "$alphabet.db" --alphabet "$alphabet" --ksize "$k" --max-evalue inf --output "$alphabet.all.csv"
done
ks search --query "$QUERY" --target hp_lehninger2.db --alphabet hp_lehninger2 --ksize 12 --min-shared-kmers 0 --extend-mismatch-penalty 0 --max-evalue inf --output fixture.csv
# Invalid cutoffs must fail before any search runs.
status=0
ks search --query "$QUERY" --target hp_lehninger2.db --max-evalue 0 > "$OUT/invalid-cutoff.txt" 2>&1 || status=$?
if [[ "$status" -ne 2 ]] || ! grep -Fq -- '--max-evalue' "$OUT/invalid-cutoff.txt" || \
   ! grep -Fq -- 'must be above 0' "$OUT/invalid-cutoff.txt"; then
    cat "$OUT/invalid-cutoff.txt"
    echo "ERROR: expected the zero-cutoff parser error, got exit $status"; exit 1
fi
cp "$JOB"/*.csv "$OUT/"
python3 "$INPUT/check_release_image.py" "$JOB" "$VERSION" "$COMMIT" | tee "$OUT/summary.txt"
echo 'RELEASE IMAGE CHECK PASSED'
