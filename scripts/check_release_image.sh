#!/bin/bash
#SBATCH --job-name=kmerseek-image-check
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
# Test a kmerseek release image on Sherlock. Usage, from a login node:
#   sbatch scripts/check_release_image.sh <folder> docker://olgabot/kmerseek@sha256:<digest> <version> <commit>
# <folder> holds inputs.tar.gz (made with git archive from <commit>, see
# docs/release-0.6.1/image.md) and check_release_image.py from the same commit as this file.
# --no-requeue: a requeued job keeps its job ID and would find its own result folder.
set -euo pipefail
INPUT=${1:?input folder}
IMAGE=${2:?immutable Docker image reference}
VERSION=${3:?expected kmerseek version, e.g. 0.6.1}
COMMIT=${4:?expected source commit, 40 hex digits}
if [[ ! "$IMAGE" =~ ^docker://olgabot/kmerseek@sha256:[0-9a-f]{64}$ ]]; then
    echo 'Supply the commit-verified image by its immutable Docker digest' >&2
    exit 1
fi
if [[ ! "$VERSION" =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]]; then
    echo "Version '$VERSION' is not of the form 0.6.1" >&2
    exit 1
fi
if [[ ! "$COMMIT" =~ ^[0-9a-f]{40}$ ]]; then
    echo "Commit '$COMMIT' is not 40 lower-case hex digits" >&2
    exit 1
fi
for file in inputs.tar.gz check_release_image.py; do
    [[ -f "$INPUT/$file" ]] || { echo "Missing $INPUT/$file" >&2; exit 1; }
done
OUT="$INPUT/result_${SLURM_JOB_ID:?Run inside Slurm}"
if [[ -e "$OUT" ]]; then
    echo "$OUT already exists; move it away to run again in this job" >&2
    exit 1
fi
module load devel python/3.12.1
check() { python3 -I "$INPUT/check_release_image.py" "$@"; }
PREFLIGHT=$(check preflight "$INPUT/inputs.tar.gz" "$VERSION" "$COMMIT")
mkdir "$OUT"
JOB=$(mktemp -d "${L_SCRATCH_JOB:?Run inside Slurm}/kmerseek-release-check.XXXXXX")
export APPTAINER_CACHEDIR="$JOB/cache" APPTAINER_TMPDIR="$JOB/tmp"
mkdir "$APPTAINER_CACHEDIR" "$APPTAINER_TMPDIR"
export APPTAINERENV_RAYON_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
tar -xzf "$INPUT/inputs.tar.gz" -C "$JOB"

ks() { apptainer exec --cleanenv --bind "$JOB:/work" --pwd /work "$JOB/kmerseek.sif" /usr/local/bin/kmerseek "$@"; }

run_checks() {
    # Node-local scratch is deleted when the job ends: keep whatever searches finished
    # when a later step fails.
    trap 'cp "$JOB"/*.csv "$OUT/" 2>/dev/null || true' EXIT
    {
        printf 'expected_source_commit=%s\nimage=%s\njob=%s\n' "$COMMIT" "$IMAGE" "$SLURM_JOB_ID"
        # Under sbatch, $0 is Slurm's copy of this script, so name the file it is.
        printf '%s  check_release_image.sh (run as %s)\n' "$(sha256sum < "$0" | cut -d' ' -f1)" "$0"
        sha256sum "$INPUT/check_release_image.py" "$INPUT/inputs.tar.gz"
        echo "preflight: $PREFLIGHT"
    } | tee "$OUT/provenance.txt"
    apptainer pull "$JOB/kmerseek.sif" "$IMAGE"
    apptainer inspect --json "$JOB/kmerseek.sif" | tee "$OUT/image-metadata.json" > "$JOB/image-metadata.json"
    ks --version | tee "$OUT/version.txt"
    check labels "$JOB/image-metadata.json" "$OUT/version.txt" "$VERSION" "$COMMIT"
    ks search --help > "$OUT/search-help.txt"
    ks index --help > "$OUT/index-help.txt"
    local fixture=tests/testdata/fasta/bcl2_first25_uniprotkb_accession_O43236_OR_accession_2025_02_06.fasta.gz
    QUERY=tests/testdata/fasta/ced9.fasta
    local spec alphabet k
    for spec in hp_lehninger2:12 gbmr4:10 protein20:5; do
        alphabet=${spec%:*}; k=${spec#*:}
        ks index --input "$fixture" --output "$alphabet.db" --alphabet "$alphabet" --ksize "$k"
        ks search --query "$fixture" --target "$alphabet.db" --alphabet "$alphabet" --ksize "$k" --output "$alphabet.default.csv"
        ks search --query "$fixture" --target "$alphabet.db" --alphabet "$alphabet" --ksize "$k" --max-evalue inf --output "$alphabet.all.csv"
    done
    ks search --query "$QUERY" --target hp_lehninger2.db --alphabet hp_lehninger2 --ksize 12 --min-shared-kmers 0 --extend-mismatch-penalty 0 --max-evalue inf --output fixture.csv
    # The chained search of test_cli_chaining_never_drops_a_pair, which 0.6.0 fails.
    ks index --input "$fixture" --output hp.db --alphabet hp --ksize 12 --ka-queries 0
    ks search --query "$fixture" --target hp.db --alphabet hp --ksize 12 --max-evalue 1e-3 \
        --extend-mismatch-penalty 2 --ka-k 0.03 --pr-same-from pair \
        --chain-max-gap 100 --chain-max-shift 50 --output chain.csv
    # Invalid cutoffs must fail before any search runs.
    status=0
    ks search --query "$QUERY" --target hp_lehninger2.db --max-evalue 0 > "$OUT/invalid-cutoff.txt" 2>&1 || status=$?
    if [[ "$status" -ne 2 ]] || ! grep -Fq -- '--max-evalue' "$OUT/invalid-cutoff.txt" || \
       ! grep -Fq -- 'must be above 0' "$OUT/invalid-cutoff.txt"; then
        cat "$OUT/invalid-cutoff.txt"
        echo "ERROR: expected the zero-cutoff parser error, got exit $status"; exit 1
    fi
    cp "$JOB"/*.csv "$OUT/"  # the EXIT trap does not run when this ends normally on every bash
    check results "$JOB" | tee "$OUT/summary.txt"
    cp "$JOB/pairs.tsv" "$OUT/"
    echo 'RELEASE IMAGE CHECK PASSED'
}

# A pipeline, not `exec > >(tee ...)`: bash waits for tee, so the log keeps its last line.
run_checks 2>&1 | tee "$OUT/check.log"
