#!/bin/bash
#SBATCH --job-name=supp-evalues
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --partition=normal
set -euo pipefail
module load system git/2.45.1 python/3.12.1 rust/1.90.0 llvm/17.0.6 cmake/3.31.4 gcc/14.2.0
llvm=$(dirname "$(dirname "$(command -v clang)")")
CPATH=$(printf '%s' "${CPATH:-}" | tr ':' '\n' | grep -v "^$llvm" | paste -sd: -)
export CPATH LIBCLANG_PATH=$llvm/lib CC=gcc CXX=g++ CARGO_HOME=$SCRATCH/.cargo RAYON_NUM_THREADS=$SLURM_CPUS_PER_TASK
root=$PWD
out=$root/results-$SLURM_JOB_ID
mkdir "$out"
main=$SCRATCH/evalue_check/shared/bin/kmerseek.before
test "$(cat "$main.commit")" = 84cda781b2d3db4ad26f0b317b39bc07ed7b461f
"$main" --version
cd "$L_SCRATCH_JOB"
run(){
    local a=$1 k=$2 mode=$3 bin=$main opts="" q db stem log
    if [[ $mode == area || $mode == filter ]]; then
        bin=$CARGO_TARGET_DIR/release/kmerseek
        opts="--ka-area score-length"
        if [[ $mode == filter ]]; then opts="--ka-min-shared-kmers 2"; fi
    elif [[ $mode == auto ]]; then
        bin=$CARGO_TARGET_DIR/release/kmerseek
        opts="--ka-constants auto"
    fi
    for run in base known; do
        q=yeast_shuffled.sub8 db=ecoli
        if [[ $run == known ]]; then q=ecoli_random.sub8 db=ecoli_random; fi
        stem=$mode.$a.$run
        log=$out/$stem.index.log
        echo "$(date -Iseconds) $stem"
        timeout 3600 "$bin" index --input "$root/$db.fasta" --output "$stem.db" --alphabet "$a" --ksize "$k" $opts >"$log" 2>&1 || return $?
        if ! grep -q 'fitted now:' "$log"; then
            [[ $mode == auto ]] && grep -q 'computed now: closed form' "$log" &&
                grep -q 'K and r_database: closed form .*: K .*r_database 1$' "$log" || return 3
        fi
        timeout 3600 "$bin" search --query "$root/$q.fasta" --target "$stem.db" --alphabet "$a" --ksize "$k" --max-evalue 100 --chain-max-gap 0 --chain-max-shift 0 --output "$stem.csv" >"$out/$stem.search.log" 2>&1 || return $?
        python3 "$root/found_over_expected.py" "$root/$q.fasta" "$stem.csv" >"$out/$stem.tmp" || return $?
        mv "$out/$stem.tmp" "$out/$stem.counts"
    done
}
if [[ ${1:-} == later || ${1:-} == filter ]]; then
    for variant in area filter; do
        if [[ $1 == filter && $variant == area ]]; then continue; fi
        export CARGO_TARGET_DIR=$root/$variant/target
        cargo build --manifest-path "$root/$variant/Cargo.toml" --release --locked --bin kmerseek >"$out/$variant.build.log" 2>&1 || { echo "$variant build failed"; continue; }
        "$CARGO_TARGET_DIR/release/kmerseek" index --help >"$out/$variant.help"
        expected=--ka-area
        if [[ $variant == filter ]]; then expected=--ka-min-shared-kmers; fi
        grep -q -- " $expected <" "$out/$variant.help"
        for spec in hp_lehninger2:15 gbmr4:10 protein20:5; do
            run "${spec%:*}" "${spec#*:}" "$variant" || echo "$variant $spec failed $?"
        done
    done
    exit 0
fi
if [[ ${1:-} != auto-protein20 ]]; then
    run hp_lehninger2 15 check || echo "check failed $?"
fi
export CARGO_TARGET_DIR=$root/auto/target-auto
cargo build --manifest-path "$root/auto/Cargo.toml" --release --locked --bin kmerseek >"$out/build.log" 2>&1
"$CARGO_TARGET_DIR/release/kmerseek" index --help >"$out/auto.help"
grep -q -- ' --ka-constants <' "$out/auto.help"
if [[ ${1:-} == auto-protein20 ]]; then
    run protein20 5 auto
    exit 0
fi
for spec in hp_lehninger2:15 gbmr4:10 protein20:5; do
    run "${spec%:*}" "${spec#*:}" auto || echo "$spec failed $?"
done
while IFS=, read -r a n k date; do
    [[ $a == alphabet || $date == 2026-12-25 ]] && continue
    run "$a" "$k" default || echo "$a failed $?"
done < <(tr -d '\r' < "$root/alphabets.csv")
