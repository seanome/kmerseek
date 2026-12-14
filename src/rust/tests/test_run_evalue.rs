//! Checks of `region_run_evalue` (`evalue::run_evalue`) against real searches.

use std::io::Write;
use std::path::Path;

use tempfile::TempDir;

use crate::evalue::{run_evalue, EvalueSource, SplitMix64};
use crate::index::ProteomeIndex;
use crate::search::{
    PrSameScope, ProteinSearcher, SearchFilters, SearchResult, DEFAULT_BATCH_SIZE,
};
use crate::sketch::ProteinSketch;
use crate::tests::test_fixtures::{TEST_DECOYS_2MER_GZ, TEST_FASTA_GZ};

/// `scaled` of 1 keeps every k-mer in the sketch, so the search is exact and the counts can
/// be compared with a walk along every diagonal.
const SCALED_ALL_KMERS: u32 = 1;

/// The count tests assert that the counted number of runs is within this many Poisson
/// standard deviations of the predicted number.
const MAX_STANDARD_DEVIATIONS: f64 = 3.0;

/// The count tests assert only where the Poisson spread (sd / predicted) is below this. The
/// largest spread asserted is 12.7% (see the table above the test), so 0.15 admits it.
const MAX_RELATIVE_SPREAD: f64 = 0.15;

/// Amino-acid composition of UniProtKB/Swiss-Prot release 2026_03, in percent
/// (web.expasy.org/docs/relnotes/relstat.html), in alphabetical order of one-letter code.
const SWISSPROT_2026_03_PERCENT: [(u8, f64); 20] = [
    (b'A', 8.25),
    (b'C', 1.38),
    (b'D', 5.46),
    (b'E', 6.71),
    (b'F', 3.86),
    (b'G', 7.07),
    (b'H', 2.27),
    (b'I', 5.90),
    (b'K', 5.79),
    (b'L', 9.64),
    (b'M', 2.41),
    (b'N', 4.06),
    (b'P', 4.75),
    (b'Q', 3.93),
    (b'R', 5.52),
    (b'S', 6.66),
    (b'T', 5.36),
    (b'V', 6.85),
    (b'W', 1.10),
    (b'Y', 2.92),
];

/// A protein of `len` residues, each drawn on its own from the Swiss-Prot composition.
fn random_protein(rng: &mut SplitMix64, len: usize) -> String {
    let total: f64 = SWISSPROT_2026_03_PERCENT.iter().map(|&(_, p)| p).sum();
    (0..len)
        .map(|_| {
            // The top 53 bits as a uniform number in [0, 1), scaled to the percent total.
            let mut u = (rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64 * total;
            for &(residue, p) in &SWISSPROT_2026_03_PERCENT {
                if u < p {
                    return residue as char;
                }
                u -= p;
            }
            // Floating-point rounding can leave u a hair above the last cumulative sum.
            'Y'
        })
        .collect()
}

fn write_random_fasta(path: &Path, prefix: &str, n: usize, len: usize, rng: &mut SplitMix64) {
    let mut file = std::fs::File::create(path).unwrap();
    for i in 0..n {
        writeln!(file, ">{prefix}{i}\n{}", random_protein(rng, len)).unwrap();
    }
}

/// Every sketch of a FASTA, indexed at `moltype` and `ksize`, with sequences stored.
fn sketches(dir: &Path, fasta: &str, moltype: &str, ksize: u32) -> Vec<ProteinSketch> {
    let index = ProteomeIndex::new(dir, ksize, SCALED_ALL_KMERS, moltype, true).unwrap();
    index.process_fasta(fasta, 0, DEFAULT_BATCH_SIZE).unwrap();
    index.load_state().unwrap();
    sorted_by_name(&index)
}

/// The sketches an index holds, in order of name.
fn sorted_by_name(index: &ProteomeIndex) -> Vec<ProteinSketch> {
    let mut out: Vec<_> = index.get_signatures().iter().map(|e| e.value().clone()).collect();
    out.sort_by(|a, b| a.signature().name.cmp(&b.signature().name));
    out
}

/// Exact search of every query in `query_fasta` against `target_fasta`, with every filter
/// open, and the target sketches (read back from the searched index) for recounting
/// compositions.
fn exact_search(
    query_fasta: &str,
    target_fasta: &str,
    moltype: &str,
    ksize: u32,
    scope: PrSameScope,
) -> (Vec<SearchResult>, Vec<ProteinSketch>, Vec<ProteinSketch>) {
    let dir = TempDir::new().unwrap();
    let index =
        ProteomeIndex::new(dir.path().join("t"), ksize, SCALED_ALL_KMERS, moltype, true).unwrap();
    index.process_fasta(target_fasta, 0, DEFAULT_BATCH_SIZE).unwrap();
    let mut searcher = ProteinSearcher::new(index).unwrap();
    searcher.set_pr_same_scope(scope).unwrap();
    // process_fasta streams sketches to disk; read them back to recount compositions.
    searcher.index().load_state().unwrap();
    let targets = sorted_by_name(searcher.index());
    let queries = sketches(&dir.path().join("q"), query_fasta, moltype, ksize);
    let results = searcher.search(&queries, &SearchFilters::default()).unwrap();
    (results, queries, targets)
}

/// Chance that two positions, one from each encoded sequence, share a class, counted here
/// rather than taken from the search.
fn pr_same(q: &[u8], t: &[u8]) -> f64 {
    let fraction = |s: &[u8], c: u8| s.iter().filter(|&&b| b == c).count() as f64 / s.len() as f64;
    let mut classes: Vec<u8> = q.iter().chain(t).copied().collect();
    classes.sort_unstable();
    classes.dedup();
    classes.iter().map(|&c| fraction(q, c) * fraction(t, c)).sum()
}

fn encoded(sketch: &ProteinSketch) -> &[u8] {
    sketch.get_moltype_sequence().unwrap().as_bytes()
}

/// Every (query, target) pair of encoded sequences.
fn pairs<'a>(
    queries: &'a [ProteinSketch],
    targets: &'a [ProteinSketch],
) -> impl Iterator<Item = (&'a [u8], &'a [u8])> {
    queries.iter().flat_map(move |q| targets.iter().map(move |t| (encoded(q), encoded(t))))
}

/// Length of every maximal run of equal letters on any diagonal of `q` against `t`, found
/// by walking every diagonal: what the search should report, independent of how it finds
/// regions.
fn run_lengths(q: &[u8], t: &[u8]) -> Vec<u32> {
    let mut lengths = Vec::new();
    for offset in -(q.len() as isize - 1)..t.len() as isize {
        let q_start = (-offset).max(0) as usize;
        let t_start = offset.max(0) as usize;
        let mut run = 0;
        for (&a, &b) in q[q_start..].iter().zip(&t[t_start..]) {
            if a == b {
                run += 1;
            } else if run > 0 {
                lengths.push(run);
                run = 0;
            }
        }
        if run > 0 {
            lengths.push(run);
        }
    }
    lengths
}

/// Seed for the random queries and targets: the date the test was written, 2026-09-24.
/// Any seed works; this one is fixed so the pinned counts below repeat.
const RANDOM_SEQUENCE_SEED: u64 = 20_260_924;

/// For each L0: regions the search reported with run_length >= L0, and the sum of E_run at
/// L0 over every query-target pair, including the pairs that share no k-mer at all.
fn counted_and_predicted(moltype: &str, ksize: u32, l0s: &[u32]) -> Vec<(u32, usize, f64)> {
    const N_QUERIES: usize = 10;
    const N_TARGETS: usize = 40;
    const LENGTH: usize = 1000;
    let dir = TempDir::new().unwrap();
    let (q_fasta, t_fasta) = (dir.path().join("q.fasta"), dir.path().join("t.fasta"));
    let mut rng = SplitMix64::new(RANDOM_SEQUENCE_SEED);
    write_random_fasta(&q_fasta, "query", N_QUERIES, LENGTH, &mut rng);
    write_random_fasta(&t_fasta, "target", N_TARGETS, LENGTH, &mut rng);
    let (results, queries, targets) = exact_search(
        q_fasta.to_str().unwrap(),
        t_fasta.to_str().unwrap(),
        moltype,
        ksize,
        PrSameScope::Region,
    );
    let scanned_runs: Vec<u32> =
        pairs(&queries, &targets).flat_map(|(q, t)| run_lengths(q, t)).collect();
    l0s.iter()
        .map(|&l0| {
            let counted = results
                .iter()
                .flat_map(|r| &r.matched_regions)
                .filter(|region| region.run_length >= l0)
                .count();
            let predicted: f64 = pairs(&queries, &targets)
                .map(|(q, t)| run_evalue(pr_same(q, t), l0, q.len() as f64, t.len() as f64, 1.0))
                .sum();
            let scanned = scanned_runs.iter().filter(|&&length| length >= l0).count();
            assert_eq!(counted, scanned, "{moltype} L0={l0}: the search missed or split runs");
            (l0, counted, predicted)
        })
        .collect()
}

/// Random sequences: on sequences whose letters are drawn independently, the number of runs
/// at least L0 long that an exact search reports matches the sum of E_run over all pairs,
/// within `MAX_STANDARD_DEVIATIONS` Poisson standard deviations. Ten 1,000-residue queries
/// against forty 1,000-residue targets. The counts also equal a walk along every diagonal
/// (`run_lengths`), so the search neither misses nor splits a run.
///
/// The formula counts m x n places a run can start, but a run of L0 cannot start in the last
/// L0 - 1 positions of either sequence, so it predicts (1 - (L0 - 1) / 1000)^2 too many:
/// 2.2% at L0 = 12, 3.8% at L0 = 20. Where the counts are in the tens of thousands the
/// Poisson spread (0.4%) is smaller than that, and the counts fall outside 3 standard
/// deviations for this reason alone. The assertions use the L0 where the spread is 3.5% to
/// 12.7%, larger than the edge effect. The shorter L0 are listed for the record.
///
/// | alphabet      | k  | L0 | counted | predicted | spread | asserted |
/// |---------------|----|----|---------|-----------|--------|----------|
/// | hp_lehninger2 | 12 | 12 | 49,254  | 50,469.8  | 0.4%   | no       |
/// | hp_lehninger2 | 12 | 16 | 3,220   | 3,188.6   | 1.8%   | no       |
/// | hp_lehninger2 | 12 | 18 | 795     | 801.5     | 3.5%   | yes      |
/// | hp_lehninger2 | 12 | 19 | 402     | 401.9     | 5.0%   | yes      |
/// | hp_lehninger2 | 12 | 20 | 225     | 201.5     | 7.0%   | yes      |
/// | gbmr4         | 10 | 10 | 30,439  | 31,364.5  | 0.6%   | no       |
/// | gbmr4         | 10 | 13 | 2,093   | 2,165.2   | 2.1%   | no       |
/// | gbmr4         | 10 | 15 | 327     | 364.9     | 5.2%   | yes      |
/// | gbmr4         | 10 | 16 | 128     | 149.9     | 8.2%   | yes      |
/// | gbmr4         | 10 | 17 | 50      | 61.6      | 12.7%  | yes      |
///
/// Drawn in `docs/images/run_evalue_checks.png`, panel a, with the edge effect.
///
/// The counts are pinned; the sequences are seeded. Every counted value above is in
/// `docs/images/run_evalue_checks/random_sequences_runs.tsv`; `write_run_evalue_figure_data`
/// (below) regenerates it. This checks the code against the formula. It says nothing about
/// real proteins, whose classes repeat in patterns: see
/// `region_run_evalue_on_2mer_shuffled_decoys`.
#[test]
fn region_run_evalue_matches_runs_between_random_sequences() {
    let cases = [
        ("hp_lehninger2", 12, [(18, 795), (19, 402), (20, 225)]),
        ("gbmr4", 10, [(15, 327), (16, 128), (17, 50)]),
    ];
    for (moltype, ksize, expected) in cases {
        let l0s: Vec<u32> = expected.iter().map(|&(l0, _)| l0).collect();
        let measured = counted_and_predicted(moltype, ksize, &l0s);
        for ((l0, counted, predicted), (_, expected_count)) in measured.into_iter().zip(expected) {
            let sd = predicted.sqrt();
            assert!(
                sd / predicted < MAX_RELATIVE_SPREAD,
                "{moltype} L0={l0}: predicted only {predicted:.1}"
            );
            assert!(
                (counted as f64 - predicted).abs() <= MAX_STANDARD_DEVIATIONS * sd,
                "{moltype} L0={l0}: counted {counted}, predicted {predicted:.1}"
            );
            assert_eq!(counted, expected_count, "{moltype} L0={l0}");
        }
    }
}

fn best_run_evalue(r: &SearchResult) -> f64 {
    r.matched_regions.iter().filter_map(|region| region.run_evalue).fold(f64::INFINITY, f64::min)
}

/// Query-target pairs whose best region, by `evalue`, is at most `x`.
fn pairs_at_or_below(
    results: &[SearchResult],
    x: f64,
    evalue: impl Fn(&SearchResult) -> f64,
) -> usize {
    results.iter().filter(|r| evalue(r) <= x).count()
}

fn best_run_evalue_midp(r: &SearchResult) -> f64 {
    r.matched_regions
        .iter()
        .filter_map(|region| region.run_evalue_midp)
        .fold(f64::INFINITY, f64::min)
}

/// The smallest `region_evalue` among the pair's regions. The search is exact, so every one
/// should be the run E-value times the step factor (`EvalueSource::RunStep`); `not_run_step`
/// counts the ones that are not, and the test checks that count after measuring every case.
fn best_run_evalue_step(r: &SearchResult) -> f64 {
    r.matched_regions.iter().filter_map(|region| region.evalue).fold(f64::INFINITY, f64::min)
}

/// Regions of these pairs whose `region_evalue` is not the run E-value times the step factor.
fn not_run_step(results: &[SearchResult]) -> usize {
    results
        .iter()
        .flat_map(|r| &r.matched_regions)
        .filter(|region| region.evalue_source != Some(EvalueSource::RunStep))
        .count()
}

/// Whether `target` is one of `query`'s own shuffles. TEST_DECOYS_2MER_GZ names each decoy
/// `<source header>_shuffle<i>`.
fn is_own_shuffle(r: &SearchResult) -> bool {
    r.target_name
        .strip_prefix(r.query_name.as_str())
        .is_some_and(|rest| rest.starts_with("_shuffle"))
}

/// The run E-value on decoys: the 25 BCL-2-like proteins against 500
/// sequences shuffled with their 2-mer counts kept, 20 per protein, exact search.
///
/// Only decoys made from OTHER proteins are counted. A shuffle that keeps every adjacent
/// residue pair keeps short exact stretches of its source, so a query finds its own 20
/// shuffles far more often than chance: at protein20 k=5, 708 runs of 5 or more where the
/// run model predicts 135 (scripts/run_evalue_decoys.py). A real search has no shuffle of
/// the query in its database, so those 500 pairs, 4% of the test, are left out.
///
/// On the 480 other decoys a calibrated E-value gives 25 x 480 / 500 = 24 query-target
/// pairs with a best region at E <= 1 and 240 at E <= 10. Pinned as measured, nothing
/// tuned, with Pr(same) from each region (`--pr-same-from region`) and from the two whole
/// proteins (`--pr-same-from pair`):
///
/// | alphabet      | k  | E <= | run, region | mid-p, region | run, proteins | mid-p, proteins | calibrated |
/// |---------------|----|------|-------------|---------------|---------------|-----------------|------------|
/// | hp_lehninger2 | 15 | 1    | 4           | 5             | 6             | 11              | 24         |
/// | hp_lehninger2 | 15 | 10   | 107         | 153           | 157           | 207             | 240        |
/// | hp_lehninger2 | 12 | 1    | 4           | 5             | 6             | 11              | 24         |
/// | hp_lehninger2 | 12 | 10   | 107         | 153           | 157           | 207             | 240        |
/// | gbmr4         | 10 | 1    | 18          | 30            | 28            | 38              | 24         |
/// | gbmr4         | 10 | 10   | 141         | 177           | 178           | 246             | 240        |
/// | protein20     | 5  | 1    | 6           | 7             | 7             | 18              | 24         |
/// | protein20     | 5  | 10   | 66          | 89            | 87            | 125             | 240        |
///
/// The same counts with two of the three other ways of counting Pr(same) from the region:
/// scaled by the overlap of the two proteins' compositions (`--pr-same-from region-scaled`),
/// and with the database's composition as the background (`--pr-same-from region-database`).
/// The third, `--pr-same-from region-length-scaled`, has its own table below. Calibrated is
/// 24 at E <= 1 and 240 at E <= 10, as above:
///
/// | alphabet      | k  | E <= | run, scaled | mid-p, scaled | run, database | mid-p, database |
/// |---------------|----|------|-------------|---------------|---------------|-----------------|
/// | hp_lehninger2 | 15 | 1    | 4           | 9             | 4             | 5               |
/// | hp_lehninger2 | 15 | 10   | 129         | 177           | 114           | 154             |
/// | gbmr4         | 10 | 1    | 25          | 40            | 27            | 37              |
/// | gbmr4         | 10 | 10   | 164         | 221           | 165           | 217             |
/// | protein20     | 5  | 1    | 7           | 18            | 8             | 14              |
/// | protein20     | 5  | 10   | 82          | 115           | 83            | 95              |
///
/// Both come closer to calibrated than the region alone and stay at or below it at
/// E <= 10. At E <= 1 gbmr4 is above calibrated with both (40 and 37 at mid-p against 24),
/// as it is from the whole proteins (38). hp_lehninger2 at k=12 gives the k=15 counts.
///
/// With the overlap applied only as far as the count rests on the whole proteins
/// (`--pr-same-from region-length-scaled`), the counts fall between the region's and the
/// scaled ones: close to the region's where runs are long and classes few, close to the
/// scaled ones under protein20.
///
/// | alphabet      | k  | E <= | run, length-scaled | mid-p, length-scaled | calibrated |
/// |---------------|----|------|--------------------|----------------------|------------|
/// | hp_lehninger2 | 15 | 1    | 4                  | 5                    | 24         |
/// | hp_lehninger2 | 15 | 10   | 110                | 154                  | 240        |
/// | gbmr4         | 10 | 1    | 20                 | 30                   | 24         |
/// | gbmr4         | 10 | 10   | 150                | 193                  | 240        |
/// | protein20     | 5  | 1    | 7                  | 16                   | 24         |
/// | protein20     | 5  | 10   | 81                 | 106                  | 240        |
///
/// From the region, both E-values stay below calibrated at E <= 10. These proteins have no
/// long low-complexity stretch for the region rule to correct, so it only adds the small
/// extra caution `region_pr_same` describes. From the whole proteins, the run E-value
/// stays below calibrated at E <= 10, protein20 most; the mid-p value does too, except at
/// gbmr4 (246 against 240). k changes which pairs share a seed but not a
/// pair's run E-value, so the two hp_lehninger2 k give the same counts. Run lengths are
/// whole numbers and each extra position multiplies the run E-value by Pr(same), so the
/// runs passing E <= 10 have E-values from 10 Pr(same) to 10: from 5 at hp_lehninger2
/// (Pr(same) about 0.5) and from 0.6 at protein20 (about 0.06). The mid-p value moves the
/// cut halfway along that step. It recovers part of the shortfall wherever the run E-value
/// is below calibrated, and from the whole proteins overshoots at gbmr4 (E <= 1 and
/// E <= 10). The run E-value at hp_lehninger2 with Pr(same) from each region, at every
/// cutoff from 10^-4 to 1,000, is drawn in `docs/images/run_evalue_checks.png`, panel b.
///
/// Averaged over where the cut falls in that step, a cut at x passes x times the step factor,
/// (1 - Pr(same)) / ln(1 / Pr(same)) (`evalue::run_step_factor`), chance runs: 0.72 at
/// hp_lehninger2, 0.66 at gbmr4, 0.33 at protein20, with Pr(same) from Swiss-Prot's residue
/// frequencies (`SWISSPROT_2026_03_PERCENT`: 0.50, 0.41 and 0.060). The run E-value times the step factor (`evalue::run_evalue_step`) passes, on
/// that average, as many chance runs as its cutoff says. It is `region_evalue` here, since
/// the search is exact. Its counts, pinned as measured:
///
/// | rule                           | hp_lehninger2 15, E <= 1 / 10 | gbmr4 10 | protein20 5 | calibrated |
/// |--------------------------------|-------------------------------|----------|-------------|------------|
/// | pair                           | 15 / 216                      | 40 / 259 | 42 / 274    | 24 / 240   |
/// | region                         | 8 / 156                       | 31 / 195 | 16 / 106    | 24 / 240   |
/// | region-scaled                  | 12 / 184                      | 41 / 238 | 34 / 231    | 24 / 240   |
/// | region-length-scaled (default) | 9 / 157                       | 35 / 209 | 34 / 210    | 24 / 240   |
/// | region-database                | 8 / 158                       | 37 / 225 | 49 / 213    | 24 / 240   |
///
/// The average does not hold for every set of proteins: at E <= 1 gbmr4 and protein20 pass
/// 40 and 42 under `pair`, 1.7 and 1.8 times the calibrated 24, and protein20 passes 49
/// under `region-database`, 2.0 times, the most in the table. At E <= 10 the three alphabets
/// are within 1.3 times of each other under `pair` (216 to 274) and `region-scaled` (184
/// to 238), where the plain run E-value is about 2 times apart (87 to 178, 82 to 164). Under
/// `region` protein20 stays low (106 against 156 and 195). hp_lehninger2 at k=12 gives the
/// k=15 counts here too. The test also pins every count at E <= 0.1, where 2.4 is
/// calibrated.
#[test]
fn region_run_evalue_on_2mer_shuffled_decoys() {
    // (alphabet, k, Pr(same) rule, pairs with a region against other decoys, run E-value at
    // <= 0.1, <= 1 and <= 10, mid-p run E-value at the same cutoffs, region_evalue (run
    // E-value x step factor) at the same cutoffs)
    let expected = [
        ("hp_lehninger2", 15, PrSameScope::Pair, 8386, [0, 6, 157], [0, 11, 207], [0, 15, 216]),
        ("hp_lehninger2", 12, PrSameScope::Pair, 11940, [0, 6, 157], [0, 11, 207], [0, 15, 216]),
        ("gbmr4", 10, PrSameScope::Pair, 11231, [3, 28, 178], [4, 38, 246], [4, 40, 259]),
        ("protein20", 5, PrSameScope::Pair, 1262, [1, 7, 87], [3, 18, 125], [4, 42, 274]),
        ("hp_lehninger2", 15, PrSameScope::Region, 8386, [0, 4, 107], [0, 5, 153], [0, 8, 156]),
        ("hp_lehninger2", 12, PrSameScope::Region, 11940, [0, 4, 107], [0, 5, 153], [0, 8, 156]),
        ("gbmr4", 10, PrSameScope::Region, 11231, [2, 18, 141], [4, 30, 177], [4, 31, 195]),
        ("protein20", 5, PrSameScope::Region, 1262, [1, 6, 66], [1, 7, 89], [1, 16, 106]),
        (
            "hp_lehninger2",
            15,
            PrSameScope::RegionScaled,
            8386,
            [0, 4, 129],
            [0, 9, 177],
            [0, 12, 184],
        ),
        (
            "hp_lehninger2",
            12,
            PrSameScope::RegionScaled,
            11940,
            [0, 4, 129],
            [0, 9, 177],
            [0, 12, 184],
        ),
        ("gbmr4", 10, PrSameScope::RegionScaled, 11231, [3, 25, 164], [4, 40, 221], [6, 41, 238]),
        ("protein20", 5, PrSameScope::RegionScaled, 1262, [1, 7, 82], [3, 18, 115], [4, 34, 231]),
        (
            "hp_lehninger2",
            15,
            PrSameScope::RegionLengthScaled,
            8386,
            [0, 4, 110],
            [0, 5, 154],
            [0, 9, 157],
        ),
        (
            "hp_lehninger2",
            12,
            PrSameScope::RegionLengthScaled,
            11940,
            [0, 4, 110],
            [0, 5, 154],
            [0, 9, 157],
        ),
        (
            "gbmr4",
            10,
            PrSameScope::RegionLengthScaled,
            11231,
            [2, 20, 150],
            [4, 30, 193],
            [4, 35, 209],
        ),
        (
            "protein20",
            5,
            PrSameScope::RegionLengthScaled,
            1262,
            [1, 7, 81],
            [3, 16, 106],
            [4, 34, 210],
        ),
        (
            "hp_lehninger2",
            15,
            PrSameScope::RegionDatabase,
            8386,
            [0, 4, 114],
            [0, 5, 154],
            [0, 8, 158],
        ),
        (
            "hp_lehninger2",
            12,
            PrSameScope::RegionDatabase,
            11940,
            [0, 4, 114],
            [0, 5, 154],
            [0, 8, 158],
        ),
        ("gbmr4", 10, PrSameScope::RegionDatabase, 11231, [1, 27, 165], [3, 37, 217], [4, 37, 225]),
        ("protein20", 5, PrSameScope::RegionDatabase, 1262, [1, 8, 83], [3, 14, 95], [4, 49, 213]),
    ];
    // Every case is measured before any is checked, so one failing run reports them all.
    let (measured, not_run_step_counts): (Vec<_>, Vec<usize>) = expected
        .iter()
        .map(|&(moltype, ksize, scope, ..)| {
            let (results, queries, targets) =
                exact_search(TEST_FASTA_GZ, TEST_DECOYS_2MER_GZ, moltype, ksize, scope);
            assert_eq!((queries.len(), targets.len()), (25, 500));
            let others: Vec<SearchResult> =
                results.into_iter().filter(|r| !is_own_shuffle(r)).collect();
            let count = |e: fn(&SearchResult) -> f64| {
                [0.1, 1.0, 10.0].map(|x| pairs_at_or_below(&others, x, e))
            };
            let n = others.len();
            let step = count(best_run_evalue_step);
            let measured = (
                moltype,
                ksize,
                scope,
                n,
                count(best_run_evalue),
                count(best_run_evalue_midp),
                step,
            );
            (measured, not_run_step(&others))
        })
        .unzip();
    assert_eq!(measured, expected);
    assert_eq!(not_run_step_counts, vec![0; expected.len()]);
}

/// Decoy pairs at or below each run E-value cutoff, with pr_same from the region and from
/// the whole proteins, for panel c of `docs/images/region_pr_same_nb344.png`. Run by hand
/// with `write_region_pr_same_figure_data` (see there).
#[test]
#[ignore = "writes figure data into docs/images; run by hand"]
fn write_region_pr_same_decoy_data() {
    let dir = Path::new("docs/images/region_pr_same_nb344");
    std::fs::create_dir_all(dir).unwrap();
    let mut out = std::fs::File::create(dir.join("decoys_pairs_at_or_below.tsv")).unwrap();
    writeln!(out, "alphabet\tksize\trule\tevalue_cutoff\tpairs").unwrap();
    let cutoffs: Vec<f64> = (-16..=12).map(|i| 10f64.powf(f64::from(i) / 4.0)).collect();
    for (rule, scope) in [("region", PrSameScope::Region), ("pair", PrSameScope::Pair)] {
        let (results, _, _) =
            exact_search(TEST_FASTA_GZ, TEST_DECOYS_2MER_GZ, "hp_lehninger2", 15, scope);
        let others: Vec<SearchResult> =
            results.into_iter().filter(|r| !is_own_shuffle(r)).collect();
        for &x in &cutoffs {
            let n = pairs_at_or_below(&others, x, best_run_evalue);
            writeln!(out, "hp_lehninger2\t15\t{rule}\t{x}\t{n}").unwrap();
        }
    }
}

/// Folder, relative to the crate root, for the tables `scripts/plot_run_evalue_checks.py`
/// draws.
const FIGURE_DATA_DIR: &str = "docs/images/run_evalue_checks";

/// Writes the numbers behind `docs/images/run_evalue_checks.png`, over more L0 and more
/// E-value cutoffs than the two tests above pin. Run by hand when either test changes:
///
/// ```text
/// cargo test --no-default-features --lib write_run_evalue_figure_data -- --ignored
/// python scripts/plot_run_evalue_checks.py
/// ```
#[test]
#[ignore = "writes figure data into docs/images; run by hand"]
fn write_run_evalue_figure_data() {
    std::fs::create_dir_all(FIGURE_DATA_DIR).unwrap();
    let mut runs =
        std::fs::File::create(Path::new(FIGURE_DATA_DIR).join("random_sequences_runs.tsv"))
            .unwrap();
    writeln!(runs, "alphabet\tksize\tl0\tcounted\tpredicted").unwrap();
    for (moltype, ksize, l0s) in [("hp_lehninger2", 12, 12..=22), ("gbmr4", 10, 10..=19)] {
        let l0s: Vec<u32> = l0s.collect();
        for (l0, counted, predicted) in counted_and_predicted(moltype, ksize, &l0s) {
            writeln!(runs, "{moltype}\t{ksize}\t{l0}\t{counted}\t{predicted}").unwrap();
        }
    }
    let mut decoys =
        std::fs::File::create(Path::new(FIGURE_DATA_DIR).join("decoys_pairs_at_or_below.tsv"))
            .unwrap();
    writeln!(decoys, "alphabet\tksize\tn_queries\tevalue_cutoff\tpairs").unwrap();
    // Cutoffs from 10^-4 to 10^3, four per factor of ten.
    let cutoffs: Vec<f64> = (-16..=12).map(|i| 10f64.powf(f64::from(i) / 4.0)).collect();
    // The figure shows pr_same from the whole proteins, as when it was drawn.
    for ksize in [15, 12] {
        let (results, queries, _) = exact_search(
            TEST_FASTA_GZ,
            TEST_DECOYS_2MER_GZ,
            "hp_lehninger2",
            ksize,
            PrSameScope::Region,
        );
        let others: Vec<SearchResult> =
            results.into_iter().filter(|r| !is_own_shuffle(r)).collect();
        for &x in &cutoffs {
            let n = pairs_at_or_below(&others, x, best_run_evalue);
            writeln!(decoys, "hp_lehninger2\t{ksize}\t{}\t{x}\t{n}", queries.len()).unwrap();
        }
    }
}
