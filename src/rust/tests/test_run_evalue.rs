//! Checks of `region_run_evalue` (`evalue::run_evalue`) against real searches.

use std::io::Write;
use std::path::Path;

use rstest::rstest;
use tempfile::TempDir;

use crate::evalue::{run_evalue, DecoyNull, RunCalibration, SplitMix64};
use crate::index::ProteomeIndex;
use crate::search::{
    ExtensionScoring, KaCalibrationSettings, PrSameScope, ProteinSearcher, RunCalibrationReport,
    RunFitRefusal, SearchFilters, SearchResult, DEFAULT_BATCH_SIZE, DEFAULT_MISMATCH_PENALTY,
    DEFAULT_XDROP,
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
    searcher.set_pr_same_scope(scope);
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
/// tuned, with Pr(same) from each region (the default) and from the two whole proteins
/// (`--pr-same-from protein`):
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
#[test]
fn region_run_evalue_on_2mer_shuffled_decoys() {
    // (alphabet, k, Pr(same) rule, pairs with a region against other decoys, run E-value at
    // <= 1 and <= 10, mid-p run E-value at <= 1 and <= 10)
    let expected = [
        ("hp_lehninger2", 15, PrSameScope::Protein, 8386, [6, 157], [11, 207]),
        ("hp_lehninger2", 12, PrSameScope::Protein, 11940, [6, 157], [11, 207]),
        ("gbmr4", 10, PrSameScope::Protein, 11231, [28, 178], [38, 246]),
        ("protein20", 5, PrSameScope::Protein, 1262, [7, 87], [18, 125]),
        ("hp_lehninger2", 15, PrSameScope::Region, 8386, [4, 107], [5, 153]),
        ("hp_lehninger2", 12, PrSameScope::Region, 11940, [4, 107], [5, 153]),
        ("gbmr4", 10, PrSameScope::Region, 11231, [18, 141], [30, 177]),
        ("protein20", 5, PrSameScope::Region, 1262, [6, 66], [7, 89]),
    ];
    // Every case is measured before any is checked, so one failing run reports them all.
    let measured: Vec<_> = expected
        .iter()
        .map(|&(moltype, ksize, scope, ..)| {
            let (results, queries, targets) =
                exact_search(TEST_FASTA_GZ, TEST_DECOYS_2MER_GZ, moltype, ksize, scope);
            assert_eq!((queries.len(), targets.len()), (25, 500));
            let others: Vec<SearchResult> =
                results.into_iter().filter(|r| !is_own_shuffle(r)).collect();
            let count =
                |e: fn(&SearchResult) -> f64| [1.0, 10.0].map(|x| pairs_at_or_below(&others, x, e));
            let n = others.len();
            (moltype, ksize, scope, n, count(best_run_evalue), count(best_run_evalue_midp))
        })
        .collect();
    assert_eq!(measured, expected);
}

fn best_run_evalue_fitted(r: &SearchResult) -> f64 {
    r.matched_regions
        .iter()
        .filter_map(|region| region.run_evalue_fitted)
        .fold(f64::INFINITY, f64::min)
}

/// Why protein20 at k=5 gets no run fit on the decoys: at the first bin placement only 2
/// run lengths above the peak hold 30 chance runs.
const TOO_FEW_BINS: RunFitRefusal = RunFitRefusal::TooFewBins { offset: 0.0, usable: 2 };

/// Why hp_lehninger2 at k=15 under region-database gets no run fit on the decoys: at the
/// first bin placement the line goes through bins 15 to 17, at x = 15 and 17 run positions
/// of 0.6931 nats (ln(1 / Pr(same)) of the database), 1.39 nats apart.
const HP_DATABASE_NARROW: RunFitRefusal = RunFitRefusal::NarrowWindow {
    offset: 0.0,
    lo: 10.396_490_963_218_959,
    hi: 11.782_689_758_314_82,
};

/// Database sequences the run fit of the decoy test searches: 100 of the 500 decoys.
const DECOY_FIT_QUERIES: usize = 100;

/// Exact search of the 25 BCL-2-like proteins against the 500 decoys, after fitting K_run
/// and r_run on `DECOY_FIT_QUERIES` of the decoys, each shuffled once more. The fit never
/// sees the 25 queries. Returns the hits on other proteins' decoys, and the fit's report.
fn fitted_decoy_search(
    moltype: &str,
    ksize: u32,
    scope: PrSameScope,
) -> (Vec<SearchResult>, RunCalibrationReport) {
    let dir = TempDir::new().unwrap();
    let index =
        ProteomeIndex::new(dir.path().join("t"), ksize, SCALED_ALL_KMERS, moltype, true).unwrap();
    index.process_fasta(TEST_DECOYS_2MER_GZ, 0, DEFAULT_BATCH_SIZE).unwrap();
    let mut searcher = ProteinSearcher::new(index).unwrap();
    searcher.set_pr_same_scope(scope);
    if scope == PrSameScope::RegionDatabase {
        searcher.store_database_composition().unwrap();
    }
    let settings = KaCalibrationSettings {
        scoring: ExtensionScoring {
            mismatch_penalty: DEFAULT_MISMATCH_PENALTY,
            xdrop: DEFAULT_XDROP,
        },
        null: DecoyNull::Shuffled,
        reference: DecoyNull::Shuffled,
        reference_shuffles: 1,
        n_queries: DECOY_FIT_QUERIES,
        seed: 1,
    };
    let report = searcher.calibrate_runs(settings).unwrap();
    searcher.set_run_fit(report.fitted.as_ref().map(RunCalibration::params));
    let queries = sketches(&dir.path().join("q"), TEST_FASTA_GZ, moltype, ksize);
    let results = searcher.search(&queries, &SearchFilters::default()).unwrap();
    (results.into_iter().filter(|r| !is_own_shuffle(r)).collect(), report)
}

/// The fitted run E-value on the decoys of `region_run_evalue_on_2mer_shuffled_decoys`,
/// next to the closed-form one. K_run and r_run are fitted on 100 of the 500 decoys,
/// shuffled once more, so the 25 queries are held out of the fit.
///
/// Each of the 12,000 query-target pairs (25 queries, 480 decoys of other proteins each)
/// expects x / 500 chance hits at E <= x, so a calibrated E-value gives
/// 12,000 (1 - e^(-x / 500)) pairs with at least one: 23.98, 237.6 and 2,175.2 at
/// x = 1, 10 and 100, written 24, 238 and 2,175 below. K_run and r_run are each the
/// average over the four bin placements of `RUN_BIN_OFFSETS`. Pinned as measured, nothing
/// tuned:
///
/// | alphabet      | k  | Pr(same) from   | closed form    | fitted         | r_run | K_run |
/// |---------------|----|-----------------|----------------|----------------|-------|-------|
/// | hp_lehninger2 | 15 | proteins        | 6, 157, 1,406  | 21, 244, 2,052 | 1.014 | 0.388 |
/// | gbmr4         | 10 | proteins        | 28, 178, 1,464 | 47, 342, 2,422 | 1.034 | 0.491 |
/// | protein20     | 5  | proteins        | 7, 87, 865     | no fit         |       |       |
/// | hp_lehninger2 | 15 | region          | 4, 107, 1,135  | 18, 219, 2,091 | 1.018 | 0.318 |
/// | gbmr4         | 10 | region          | 18, 141, 1,057 | 27, 203, 2,005 | 0.915 | 0.110 |
/// | protein20     | 5  | region          | 6, 66, 697     | no fit         |       |       |
/// | hp_lehninger2 | 15 | region-scaled   | 4, 129, 1,227  | 22, 225, 2,043 | 1.014 | 0.339 |
/// | gbmr4         | 10 | region-scaled   | 25, 164, 1,270 | 30, 212, 2,088 | 0.906 | 0.113 |
/// | protein20     | 5  | region-scaled   | 7, 82, 852     | no fit         |       |       |
/// | hp_lehninger2 | 15 | region-database | 4, 114, 1,180  | no fit         |       |       |
/// | gbmr4         | 10 | region-database | 27, 165, 1,190 | 31, 209, 1,973 | 0.914 | 0.124 |
/// | protein20     | 5  | region-database | 8, 83, 939     | no fit         |       |       |
///
/// Scaling the region's value by the two proteins' overlap (`PrSameScope::RegionScaled`)
/// brings protein20's closed-form counts back to the whole proteins' (7, 82, 852 against
/// 7, 87, 865) and the two smaller alphabets about halfway. With the database's composition
/// in place of the two proteins' (`PrSameScope::RegionDatabase`) protein20 also comes back
/// (8, 83, 939), gbmr4 is close to the scaled counts, and hp_lehninger2 moves little from
/// the default (4, 114, 1,180 against 4, 107, 1,135).
///
/// The fitted counts are above the closed-form ones in every row. At E <= 10 and 100 they
/// are 0.85 to 1.11 times calibrated, except gbmr4 from the whole proteins at E <= 10
/// (342, 1.44 times). At E <= 1, where a count near 24 moves by about 5 by chance alone,
/// they are 0.75 to 1.29 times calibrated, and gbmr4 from the whole proteins 1.96 times
/// (47). A run length is a whole number, so the runs passing a cutoff have E-values from
/// the cutoff times Pr(same)^r_run up to the cutoff, and a correct K_run and r_run give
/// between that factor and 1 times calibrated; a count above 1 times means fitted
/// E-values that are too small.
///
/// Each placement alone moves the counts: with Pr(same) from the region, hp_lehninger2
/// gives 270, 232, 202 and 184 pairs at E <= 10 with bins starting 0, 0.25, 0.5 and 0.75
/// of a run position along (K_run 0.229, 0.326, 0.392 and 0.349), and the average 219.
/// gbmr4's placements agree within 5%.
///
/// No fit: protein20 at k=5 has 2 run-length bins holding 30 chance runs each, fewer than
/// the 3 a line needs. hp_lehninger2 under region-database has 3, bins 15 to 17 at
/// ln 2 = 0.69 nats each, whose first and last lie 1.39 nats apart, less than
/// `RUN_MIN_FIT_NATS`.
///
/// The calibration queries are reshuffled decoys, so each one is also searched against
/// the 19 other shuffles of its own protein, pairs the scoring here leaves out
/// (`is_own_shuffle`). `calibration_bins` drops only a query's own database entry, so
/// those pairs stay in the fit. Left out by hand (a temporary filter on the target's
/// name), the fitted counts at E <= 10 rose by 3% to 11% and K_run moved by -7% to +3%,
/// measured with one bin placement, before the fit averaged four.
///
/// The hp_lehninger2 and gbmr4 rows each take up to 2 minutes in the coverage run, where
/// a test that prints nothing for 120 s fails it (`cargo tarpaulin --timeout 120` in
/// `.github/workflows/coverage.yml`), so tarpaulin skips them (`cfg(tarpaulin)`); `cargo
/// test` runs every row.
///
/// Arguments: alphabet, k, Pr(same) rule, closed-form and fitted run E-value at <= 1, 10
/// and 100, r_run and K_run to 3 decimals, and why no fit was made.
#[rstest]
#[cfg_attr(tarpaulin, ignore)]
#[case("hp_lehninger2", 15, PrSameScope::Protein, [6, 157, 1406], [21, 244, 2052], Some((1014, 388)), None)]
#[cfg_attr(tarpaulin, ignore)]
#[case("gbmr4", 10, PrSameScope::Protein, [28, 178, 1464], [47, 342, 2422], Some((1034, 491)), None)]
#[case("protein20", 5, PrSameScope::Protein, [7, 87, 865], [0, 0, 0], None, Some(TOO_FEW_BINS))]
#[cfg_attr(tarpaulin, ignore)]
#[case("hp_lehninger2", 15, PrSameScope::Region, [4, 107, 1135], [18, 219, 2091], Some((1018, 318)), None)]
#[cfg_attr(tarpaulin, ignore)]
#[case("gbmr4", 10, PrSameScope::Region, [18, 141, 1057], [27, 203, 2005], Some((915, 110)), None)]
#[case("protein20", 5, PrSameScope::Region, [6, 66, 697], [0, 0, 0], None, Some(TOO_FEW_BINS))]
#[cfg_attr(tarpaulin, ignore)]
#[case("hp_lehninger2", 15, PrSameScope::RegionScaled, [4, 129, 1227], [22, 225, 2043], Some((1014, 339)), None)]
#[cfg_attr(tarpaulin, ignore)]
#[case("gbmr4", 10, PrSameScope::RegionScaled, [25, 164, 1270], [30, 212, 2088], Some((906, 113)), None)]
#[case("protein20", 5, PrSameScope::RegionScaled, [7, 82, 852], [0, 0, 0], None, Some(TOO_FEW_BINS))]
#[cfg_attr(tarpaulin, ignore)]
#[case("hp_lehninger2", 15, PrSameScope::RegionDatabase, [4, 114, 1180], [0, 0, 0], None, Some(HP_DATABASE_NARROW))]
#[cfg_attr(tarpaulin, ignore)]
#[case("gbmr4", 10, PrSameScope::RegionDatabase, [27, 165, 1190], [31, 209, 1973], Some((914, 124)), None)]
#[case("protein20", 5, PrSameScope::RegionDatabase, [8, 83, 939], [0, 0, 0], None, Some(TOO_FEW_BINS))]
fn fitted_run_evalue_on_2mer_shuffled_decoys(
    #[case] moltype: &str,
    #[case] ksize: u32,
    #[case] scope: PrSameScope,
    #[case] closed_form: [usize; 3],
    #[case] fitted: [usize; 3],
    #[case] line: Option<(i64, i64)>,
    #[case] refusal: Option<RunFitRefusal>,
) {
    let thousandths = |x: f64| (x * 1000.0).round() as i64;
    let (others, report) = fitted_decoy_search(moltype, ksize, scope);
    let fit = report.fitted;
    let count =
        |e: fn(&SearchResult) -> f64| [1.0, 10.0, 100.0].map(|x| pairs_at_or_below(&others, x, e));
    let measured_line = fit.map(|f| (thousandths(f.r_run), thousandths(f.k)));
    let measured =
        (count(best_run_evalue), count(best_run_evalue_fitted), measured_line, report.refusal);
    // Printed first: a failed assert aborts the test binary without its message.
    println!("{moltype} k={ksize} {scope:?}: {measured:?}");
    // All four measurements in one assert, so a failing case reports them together.
    assert_eq!(measured, (closed_form, fitted, line, refusal));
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
    for (rule, scope) in [("region", PrSameScope::Region), ("protein", PrSameScope::Protein)] {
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
