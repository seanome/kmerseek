//! The E-value of an extended region: Karlin-Altschul K and r_database fitted on the index
//! itself, and the decoys the fit is read against. `docs/evalue.md` walks through it with
//! the figures.
//!
//! E = K m n e^(-lambda S) counts the regions with score >= S expected between an
//! unrelated query of m residues and a database of n residues. lambda is solved per region
//! from its pr_same (`search::karlin_altschul_lambda`), so a region between two
//! hydrophobic stretches, whose agreement is what their compositions do by chance, gets
//! lambda 0 and no significance. K, and whether that closed-form lambda has the right scale,
//! can be read off a search: a few hundred sequences are searched against the index and
//! every region's score in nats, x = lambda S, is binned. Under the model the count
//! at x is K L N (1 - e^-w) e^-x, L the calibration residues, N the database residues and
//! w the bin width, so ln(count) against x is a line of slope -1 and intercept
//! ln(K L N (1 - e^-w)) (Altschul & Gish 1996; Pearson 1998). Minus the fitted slope is
//! r_database, the factor every region's lambda is multiplied by at search time; 1 means
//! the closed form holds. Related pairs lift the counts at high x; the fit stops below
//! that, where the real curve starts to rise above the same queries shuffled. The fit
//! goes to the count at each x, not the count at or above it, because a plateau of
//! relatives far up the axis adds a constant to every survival count below it and would
//! flatten the slope.
//!
//! Fitting x rather than the raw score S matters on a proteome: Swiss-Prot holds pairs of
//! membrane and low-complexity proteins whose raw scores run to 60 and beyond with a slope
//! near 0.1, while ordinary pairs fall at 0.45. One line cannot serve both. In x each pair
//! is already on its own scale, and those pairs sit at x = 0.
//!
//! The sequences searched for a fit are calibration queries. Each one is made from a
//! database sequence. A decoy is a calibration query changed so that it has no relative
//! in the database: its residues shuffled, or read back to front. Every region a decoy
//! finds is a chance match, so counting a decoy's regions at each score measures how often
//! chance alone reaches that score, which is what K and r_database describe. `DecoyNull`
//! says which kind of query is used.
//!
//! This module holds the fit itself, on scores already scaled so that one bin is one
//! integer step, the record of a fit (`KaCalibration`), and the code that makes decoys.
//! `ProteinSearcher::calibrate_ka` produces the scores and the record.
//!
//! m n counts every pair of positions as a place where a region could start. A region of l
//! residues cannot start in the last l - 1 positions of a sequence, so for a short query m n
//! is too many places and E too high. `KaArea::ScoreLength` counts only the places where a
//! chance region of that score fits (`search_area`), with l the mean length of the chance
//! regions of that score (`EllTable`), and K and r_database are fitted with the same count
//! (`fit_area`). BLAST and MMseqs2 shorten both sequences for the same reason (Altschul &
//! Gish 1996).

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::alphabets::canonical_moltype;
use crate::errors::IndexResult;
use crate::index::ProteomeIndex;
use crate::search::{
    karlin_altschul_lambda, ExtensionScoring, KaCalibrationReport, KaCalibrationSettings, KaParams,
    KaSource, ProteinSearcher, DEFAULT_MISMATCH_PENALTY,
};

/// How the places where a chance region could start are counted, in the Karlin-Altschul
/// E-value and in the fit that gives its K (`--ka-area`). A K holds only for the count it was
/// fitted with.
///
/// An index stores the variant's position (`index::KaAreaEntry`): add a variant only at the
/// end, and move `index::SCHEMA_VERSION` with any other change to this list.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, clap::ValueEnum)]
pub enum KaArea {
    /// m n: every pair of a query position and a database position, whatever the region's
    /// length. The only count kmerseek 0.6.1 and earlier had.
    Residues,
    /// The pairs of positions where a region still fits in both sequences, for a region as long
    /// as chance regions with the same score are on average; at least one in the query and one
    /// in the database.
    // Counted by `search_area`, with the mean length from `EllTable`.
    ScoreLength,
}

/// The value as `--ka-area` takes it.
impl std::fmt::Display for KaArea {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            KaArea::Residues => "residues",
            KaArea::ScoreLength => "score-length",
        })
    }
}

/// Places where a region of `ell` residues could start between a query of `m` residues and
/// the database sequences:
///
/// max(1, m - ell + 1) x max(1, sum over sequences t of (n_t - ell + 1)+)
///
/// with (a)+ = max(a, 0). `length_counts` lists each sequence length n_t and how many
/// database sequences have it (`ProteomeIndex::sequence_length_counts`). `ell` is a mean, so
/// shorter regions with the same score exist and can start in a query shorter than `ell`:
/// such a query counts as one place, and the database still counts all of its own. At
/// ell = 1 it is m n.
pub fn search_area(m: f64, length_counts: &[(u32, u64)], ell: f64) -> f64 {
    let starts = |length: f64| (length - ell + 1.0).max(0.0);
    let database: f64 =
        length_counts.iter().map(|&(n_t, count)| count as f64 * starts(f64::from(n_t))).sum();
    starts(m).max(1.0) * database.max(1.0)
}

/// The bin of normalised score x = lambda S, in nats: x / `BIN_WIDTH`, rounded down.
pub fn score_bin(x: f64) -> i64 {
    (x / BIN_WIDTH).floor() as i64
}

/// The regions of a calibration run by score bin: how many, and their lengths added up.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RegionBins {
    /// Regions per bin.
    pub counts: ScoreBins,
    /// `MatchedRegion::length` summed over the regions of each bin.
    length_sums: BTreeMap<i64, u64>,
}

impl RegionBins {
    /// Count one region of `length` residues whose score is `score`, in units of
    /// `BIN_WIDTH`. A score that is not finite is left out, as in `ScoreBins::add`.
    pub fn add(&mut self, score: f64, length: u32) {
        if score.is_finite() {
            self.counts.add(score);
            *self.length_sums.entry(score.floor() as i64).or_insert(0) += u64::from(length);
        }
    }

    /// Both sets of regions in one, for counts made in parallel.
    #[must_use]
    pub fn merge(self, other: Self) -> Self {
        let mut length_sums = self.length_sums;
        for (bin, sum) in other.length_sums {
            *length_sums.entry(bin).or_insert(0) += sum;
        }
        Self { counts: self.counts.merge(other.counts), length_sums }
    }

    /// (bin, regions, their mean length) for every bin that holds at least `MIN_BIN_COUNT`
    /// regions and is not above `highest`.
    fn mean_lengths(&self, highest: i64) -> Vec<(i64, u64, f64)> {
        self.length_sums
            .range(..=highest)
            .map(|(&bin, &sum)| (bin, self.counts.count(bin), sum))
            .filter(|&(_, count, _)| count >= MIN_BIN_COUNT)
            .map(|(bin, count, sum)| (bin, count, sum as f64 / count as f64))
            .collect()
    }
}

/// Where `EllTable` took a bin's length from, written in the `--ka-survival-out` CSV.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EllSource {
    /// The mean length of the bin's own regions.
    Own,
    /// The bin has too few regions: read off the straight line between the nearest bins
    /// below and above that have enough.
    Between,
    /// Below the lowest bin with enough regions: that bin's length.
    Below,
    /// Above the highest bin with enough regions: read off the line fitted to the bins the
    /// fit used.
    Above,
}

impl std::fmt::Display for EllSource {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            EllSource::Own => "own",
            EllSource::Between => "between",
            EllSource::Below => "below",
            EllSource::Above => "above",
        })
    }
}

/// l(x): the mean length of chance regions at each score bin, from the regions of the
/// calibration queries. It belongs to one fit, is stored with it, and is never the length of
/// the region being scored.
///
/// Stored with bincode (`index::KaAreaEntry`): `index::SCHEMA_VERSION` must move with any
/// change to these fields.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EllTable {
    /// The lowest bin with enough regions, the first one in `lengths`.
    first_bin: i64,
    /// l for each bin from `first_bin` to the highest bin with enough regions, and whether it
    /// is the mean of the bin's own regions.
    lengths: Vec<(f64, bool)>,
    /// The line for the bins above: l = `intercept` + `slope` x bin.
    slope: f64,
    intercept: f64,
}

impl EllTable {
    /// The table of a fit on bins `score_lo` to `score_hi`. A bin's mean length is used when
    /// the bin holds at least `MIN_BIN_COUNT` regions and is not above `score_hi`, where
    /// related pairs begin. The line for the bins above goes through the bins of the fit,
    /// each weighted by its regions; a falling line is made flat, since a region needs more
    /// residues to score more. None when no bin of the fit holds enough regions.
    pub fn new(bins: &RegionBins, score_lo: i64, score_hi: i64) -> Option<Self> {
        let usable = bins.mean_lengths(score_hi);
        let first_bin = usable.first()?.0;
        let mut lengths = Vec::new();
        for pair in usable.windows(2) {
            let ((lo, _, ell_lo), (hi, _, ell_hi)) = (pair[0], pair[1]);
            let step = (ell_hi - ell_lo) / (hi - lo) as f64;
            lengths.extend((lo..hi).map(|b| (ell_lo + step * (b - lo) as f64, b == lo)));
        }
        lengths.push((usable[usable.len() - 1].2, true));
        let fitted: Vec<(i64, u64, f64)> =
            usable.into_iter().filter(|&(bin, _, _)| bin >= score_lo).collect();
        let (slope, intercept) = rising_line(&fitted)?;
        Some(Self { first_bin, lengths, slope, intercept })
    }

    /// The bins from the lowest to the highest with a stored length.
    fn stored(&self, bin: i64) -> Option<&(f64, bool)> {
        self.lengths.get(usize::try_from(bin - self.first_bin).ok()?)
    }

    /// Mean length of chance regions whose score falls in `bin`.
    pub fn ell(&self, bin: i64) -> f64 {
        match self.stored(bin) {
            Some(&(ell, _)) => ell,
            None if bin < self.first_bin => self.lengths[0].0,
            None => self.intercept + self.slope * bin as f64,
        }
    }

    /// Where `ell(bin)` comes from.
    pub fn source(&self, bin: i64) -> EllSource {
        match self.stored(bin) {
            Some((_, true)) => EllSource::Own,
            Some((_, false)) => EllSource::Between,
            None if bin < self.first_bin => EllSource::Below,
            None => EllSource::Above,
        }
    }
}

/// Least squares of length on bin over (bin, regions, mean length), each bin weighted by its
/// regions; returns (slope, intercept). A negative slope is made 0, which leaves the weighted
/// mean length. None without points.
fn rising_line(points: &[(i64, u64, f64)]) -> Option<(f64, f64)> {
    let total: f64 = points.iter().map(|p| p.1 as f64).sum();
    if total == 0.0 {
        return None;
    }
    let mean = |value: fn(&(i64, u64, f64)) -> f64| {
        points.iter().map(|p| p.1 as f64 * value(p)).sum::<f64>() / total
    };
    let (mean_bin, mean_ell) = (mean(|p| p.0 as f64), mean(|p| p.2));
    let (sxx, sxy) = points.iter().fold((0.0, 0.0), |(sxx, sxy), &(bin, count, ell)| {
        let dx = bin as f64 - mean_bin;
        (sxx + count as f64 * dx * dx, sxy + count as f64 * dx * (ell - mean_ell))
    });
    let slope = if sxx > 0.0 { (sxy / sxx).max(0.0) } else { 0.0 };
    Some((slope, mean_ell - slope * mean_bin))
}

/// The line of a `score-length` fit; see `fit_area`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AreaFit {
    /// K for `KaArea::ScoreLength`.
    pub k: f64,
    /// r_database for `KaArea::ScoreLength`.
    pub r_database: f64,
    /// Root mean square of the fit residuals in ln(count / places).
    pub rms_residual: f64,
}

/// Fit ln(regions in bin b / places in bin b) against b over `points`, each (bin, regions,
/// places). Places are `search_area` summed over the calibration queries at that bin's mean
/// length. With a the fall per bin and h the line's height at b = 0:
///
/// count_b = K A_b (1 - e^-a) e^(-a b), so r_database = a / `BIN_WIDTH`, K = e^h / (1 - e^-a)
///
/// The places are already divided out, so K is not divided by the query and database
/// residues. Every bin counts the same, as in `fit_bins`. Bins without a region are left
/// out. None when fewer than `MIN_FIT_POINTS` bins are left or the line does not
/// fall.
pub fn fit_area(points: &[(i64, f64, f64)]) -> Option<AreaFit> {
    let points: Vec<(f64, f64)> = points
        .iter()
        .filter(|&&(_, count, _)| count > 0.0)
        .map(|&(bin, count, places)| (bin as f64, (count / places).ln()))
        .collect();
    if points.len() < MIN_FIT_POINTS {
        return None;
    }
    let (slope, height) = line_through_f64(&points);
    if slope >= 0.0 {
        return None;
    }
    let squares: f64 = points.iter().map(|&(x, y)| (y - height - slope * x).powi(2)).sum();
    Some(AreaFit {
        k: height.exp() / (1.0 - slope.exp()),
        r_database: -slope / BIN_WIDTH,
        rms_residual: (squares / points.len() as f64).sqrt(),
    })
}

/// What a `score-length` fit used besides K and r_database.
#[derive(Debug, Clone, PartialEq)]
pub struct ScoreLengthCalibration {
    /// Mean length of chance regions by score bin; a search needs it with the fit's K.
    pub ell: EllTable,
    /// `search_area` summed over the calibration queries, for every bin that holds a region
    /// and every bin between them.
    pub places: Vec<(i64, f64)>,
}

/// One fitted (r_database, K), stored in the index under `ka_calibration` and looked up
/// at search time by its `scoring`. The seed length and alphabet are the index's.
///
/// The fit is a straight line through ln(regions in each bin of x = lambda S).
/// Minus its slope is `r_database`; its height gives `k` (see `line_through`). Bins are
/// `bin_width` nats wide, so every field named "score" below is a bin index: bin b covers
/// x in [b w, (b + 1) w).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct KaCalibration {
    /// Mismatch penalty and give-up margin the fit is for. A search with a different pair
    /// cannot use this fit.
    pub scoring: ExtensionScoring,
    /// What the calibration queries were.
    pub null: DecoyNull,
    /// Seed of the query sampler, so the fit can be reproduced.
    pub seed: u64,
    /// Calibration queries searched.
    pub n_queries: usize,
    /// Residues in the calibration queries added up: L in ln(K L N).
    pub query_residues: u64,
    /// Residues in the database (`ProteomeIndex::total_residues`): N in ln(K L N), and n in
    /// every Karlin-Altschul E-value searched with a `KaArea::Residues` fit.
    pub database_residues: u64,
    /// Regions the calibration queries produced, at any score.
    pub n_regions: usize,
    /// Chance that two positions drawn from the sampled database sequences share a class
    /// (a of the database against itself). For reporting only: the search solves lambda
    /// per pair.
    pub match_probability: f64,
    /// The closed-form lambda at `match_probability`, for reporting next to `r_database`.
    pub lambda_analytic: f64,
    /// Minus the slope of ln(count) against x = lambda S, per nat. 1 means the
    /// closed-form lambda has the right scale; a search multiplies every region's lambda
    /// by this.
    pub r_database: f64,
    /// Karlin-Altschul K: the line's height with the query residues, database size and bin
    /// width divided out. For a `KaArea::ScoreLength` fit, this and `r_database` are those of
    /// `fit_area`, and hold only with that count of places (`ProteomeIndex::stored_ka_area`).
    pub k: f64,
    /// Width of one x bin in nats (`BIN_WIDTH`).
    pub bin_width: f64,
    /// First bin the line was fitted on.
    pub score_lo: i64,
    /// Last bin the line was fitted on, inclusive.
    pub score_hi: i64,
    /// First bin above the fit that sat above the line: where related pairs begin. None
    /// when the fit ran out of counts first.
    pub bend_score: Option<i64>,
    /// Root mean square of the fit residuals in ln count, or in ln(count / places) for a
    /// `KaArea::ScoreLength` fit.
    pub rms_residual: f64,
    /// Regions with score >= s, for every bin s from the smallest score seen up to the
    /// largest, for plotting the curve the fit was read from.
    pub survival: Vec<(i64, u64)>,
    /// For the `Database` null: the same queries shuffled, searched the same way. The ratio
    /// of the two curves is what decides where the fit stops
    /// (`fit_scores_with_reference`). Empty for other nulls.
    pub reference_survival: Vec<(i64, u64)>,
    /// Minus the slope of the reference curve over the fit window, per bin. None for nulls
    /// other than `Database`.
    pub reference_lambda: Option<f64>,
    /// How the reference queries were made (`Shuffled` or `ShuffledDipeptide`). None for
    /// nulls other than `Database`.
    pub reference: Option<DecoyNull>,
}

impl KaCalibration {
    /// The two numbers a search takes from the fit. They hold only with the count of places
    /// the fit was made with, which `ProteinSearcher::resolve_ka` sets along with them.
    pub fn ka_params(&self) -> KaParams {
        KaParams { k: self.k, r_database: self.r_database }
    }

    /// The fit window in nats of x = lambda S.
    pub fn x_range(&self) -> (f64, f64) {
        (self.score_lo as f64 * self.bin_width, (self.score_hi + 1) as f64 * self.bin_width)
    }

    /// Number of score bins the line was fitted on.
    pub fn n_fit_points(&self) -> i64 {
        self.score_hi - self.score_lo + 1
    }

    /// A record with nothing in it but its key and K, for tests of how fits are stored
    /// and looked up. No number in it comes from a fit; a real one is in
    /// `search::ka_calibration_tests::test_calibrate_ka_on_first25_is_stored_and_reused`.
    #[cfg(test)]
    pub(crate) fn placeholder(scoring: ExtensionScoring, k: f64) -> Self {
        Self {
            scoring,
            null: DecoyNull::Shuffled,
            seed: 0,
            n_queries: 0,
            query_residues: 0,
            database_residues: 0,
            n_regions: 0,
            match_probability: 0.0,
            lambda_analytic: 0.0,
            r_database: 0.0,
            k,
            bin_width: BIN_WIDTH,
            score_lo: 0,
            score_hi: 0,
            bend_score: None,
            rms_residual: 0.0,
            survival: Vec::new(),
            reference_survival: Vec::new(),
            reference_lambda: None,
            reference: None,
        }
    }
}

/// Where `kmerseek index` and `kmerseek calibrate` take K and r_database from
/// (`--ka-constants`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, clap::ValueEnum)]
pub enum KaConstants {
    /// The closed form when the fitted range holds fewer than `MIN_RAW_SCORES_IN_FIT` whole
    /// raw scores (`raw_scores_in_fit`), the fitted line otherwise.
    #[default]
    Auto,
    /// The line fitted to the calibration queries' regions, however few raw scores it spans.
    Fitted,
    /// `karlin_altschul_k_theory` at the database's own match probability, and r_database 1.
    /// Falls back to the fitted line where that K does not exist: a mismatch penalty that is
    /// not a whole number, or a match probability too high for a positive lambda.
    ClosedForm,
}

impl KaConstants {
    /// Whether this choice asks for the closed form when the fitted range holds
    /// `n_raw_scores` whole raw scores (`raw_scores_in_fit`).
    pub fn wants_closed_form(self, n_raw_scores: f64) -> bool {
        match self {
            KaConstants::Auto => n_raw_scores < MIN_RAW_SCORES_IN_FIT,
            KaConstants::Fitted => false,
            KaConstants::ClosedForm => true,
        }
    }
}

/// The calibration an index of one alphabet gets when no flag says otherwise.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CalibrationDefaults {
    /// Where K and r_database come from (`--ka-constants`).
    pub constants: KaConstants,
    /// How the fit counts the places where a chance region could start. `Residues` where the
    /// other count made some E-values too low on E. coli.
    pub area: KaArea,
}

/// The calibration defaults of `alphabet`, an index's moltype such as `hp_lehninger2`. The
/// only place that names an alphabet; one that is not listed gets the general rule.
///
/// Chosen with E. coli K-12 as the database, by how many chance pairs a search finds against
/// how many its E-values promise (`docs/evalue.md`, "Which alphabets keep the line"). Each
/// alphabet was measured at the one k-mer size in `scripts/evalue_check/alphabets.tsv`.
pub fn calibration_defaults(alphabet: &str) -> CalibrationDefaults {
    let constants = match canonical_moltype(alphabet) {
        // The closed form promises 1.3 to 4 times the regions a random search finds: it leaves
        // out the seed, and at these k-mer sizes many regions with a mismatch hold no seed.
        "polarity4"
        | "aro_hyd_chg_pol4"
        | "aro_hyd_arg_chg_pol5"
        | "wwmj5"
        | "dayhoff6"
        | "funcgroups8" => KaConstants::Fitted,
        // Both ways pass, and the line's E-values are closer to the pairs found.
        "sdm12" => KaConstants::Fitted,
        _ => KaConstants::Auto,
    };
    let area = match canonical_moltype(alphabet) {
        "hp_lehninger2" | "hp_lehninger_c_nonpolar2" | "hp_pbotc_1st_ed2" | "gbmr4" => {
            KaArea::Residues
        }
        _ => KaArea::ScoreLength,
    };
    CalibrationDefaults { constants, area }
}

/// Which of the two ways K and r_database of a stored `KaCalibration` were made.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ConstantsSource {
    /// Read off the line fitted to the calibration queries' regions.
    Fitted,
    /// `karlin_altschul_k_theory` and r_database 1.
    ClosedForm,
}

/// Where the K and r_database of the fit with the same `scoring` came from. Stored under its
/// own RocksDB key (`ProteomeIndex::ka_constants`), because a field added to `KaCalibration`
/// would make every older index read wrong numbers.
///
/// Its `Display` is the line the index and search logs print, less the numbers themselves:
/// `closed form (1.4 raw scores in the fitted range, fewer than 4)`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct KaConstantsRecord {
    /// Mismatch penalty and give-up margin of the fit this describes.
    pub scoring: ExtensionScoring,
    /// Fitted line or closed form.
    pub constants_source: ConstantsSource,
    /// Whole raw scores the fitted range holds at the database's lambda (`raw_scores_in_fit`).
    pub n_raw_scores_in_fit: f64,
}

impl KaConstantsRecord {
    /// The record of a fit stored without one, as kmerseek 0.6.1 and earlier did: a fitted line.
    pub fn fitted(fit: &KaCalibration) -> Self {
        Self {
            scoring: fit.scoring,
            constants_source: ConstantsSource::Fitted,
            n_raw_scores_in_fit: raw_scores_in_fit(fit.lambda_analytic),
        }
    }

    /// The log line that names the path: `K and r_database: closed form (...): K 0.9286,
    /// r_database 1`. A fitted line's numbers are printed with the fit itself.
    pub fn log_line(&self, ka: KaParams) -> String {
        match self.constants_source {
            ConstantsSource::Fitted => format!("K and r_database: {self}"),
            ConstantsSource::ClosedForm => {
                format!("K and r_database: {self}: K {:.4}, r_database {}", ka.k, ka.r_database)
            }
        }
    }
}

impl std::fmt::Display for KaConstantsRecord {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let source = match self.constants_source {
            ConstantsSource::Fitted => "fitted",
            ConstantsSource::ClosedForm => "closed form",
        };
        write!(f, "{source} ({:.1} raw scores in the fitted range", self.n_raw_scores_in_fit)?;
        if self.n_raw_scores_in_fit < MIN_RAW_SCORES_IN_FIT {
            write!(f, ", fewer than {MIN_RAW_SCORES_IN_FIT}")?;
        }
        write!(f, ")")
    }
}

/// One line: what was searched, what was fitted, and where the line was read.
impl std::fmt::Display for KaCalibration {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{} {} queries, {} regions; r_database {:.3} per nat of lambda S (1 = closed form holds; closed form {:.3} at the database's match probability {:.3}), K {:.4}, fit on x {:.1}..{:.1}",
            self.n_queries,
            self.null,
            self.n_regions,
            self.r_database,
            self.lambda_analytic,
            self.match_probability,
            self.k,
            self.x_range().0,
            self.x_range().1,
        )?;
        if let Some(bend) = self.bend_score {
            let what = if self.null == DecoyNull::Database {
                "relatives from"
            } else {
                "counts rise above the line from"
            };
            write!(f, ", {what} x {:.1}", bend as f64 * self.bin_width)?;
        }
        write!(f, ", rms {:.3}", self.rms_residual)?;
        if let Some(reference_lambda) = self.reference_lambda {
            write!(
                f,
                "; {} reference slope {:.3} over the same bins",
                self.reference.map_or("shuffled".to_string(), |r| r.to_string()),
                reference_lambda / self.bin_width
            )?;
        }
        Ok(())
    }
}

/// Width of one bin of the normalised score x = lambda S, in nats. Half a nat is about
/// one raw score unit at lambda 0.45.
pub const BIN_WIDTH: f64 = 0.5;

/// Fewest regions a score bin needs to enter the fit; below this the Poisson noise in
/// ln count (about 1 / sqrt(count)) is larger than the effects being fitted.
pub const MIN_BIN_COUNT: u64 = 30;

/// The fit uses at most this many score bins, the highest ones below the related pairs,
/// so the slope is read as close to the scores that decide a hit as those pairs allow.
pub const FIT_WINDOW: usize = 8;

/// Fewest bins a fit is accepted on.
pub const MIN_FIT_POINTS: usize = 4;

/// Fewest whole raw scores the fitted range has to hold for `KaConstants::Auto` to keep the
/// fitted line. The same number as `MIN_FIT_POINTS`, for the same reason: four points are the
/// fewest that can show a line is wrong. Raw scores are whole numbers, so in a large alphabet,
/// where one of them is worth several nats, most of the fitted bins hold no score of an
/// ordinary pair and the slope is noise.
pub const MIN_RAW_SCORES_IN_FIT: f64 = 4.0;

/// How many whole raw scores the fitted range holds: its width, `FIT_WINDOW` bins of
/// `BIN_WIDTH` nats, over the nats one raw score is worth, `lambda_database`
/// (`karlin_altschul_lambda` at the database's match probability):
///
/// N = FIT_WINDOW x BIN_WIDTH / lambda_database
///
/// 8.3 with two equal classes (lambda 0.48) and 1.4 under protein20 (lambda 2.79), at mismatch
/// penalty 2. Infinite at lambda 0, where every raw score is worth 0 nats.
pub fn raw_scores_in_fit(lambda_database: f64) -> f64 {
    FIT_WINDOW as f64 * BIN_WIDTH / lambda_database
}

/// A bin whose ln count sits more than this many units of counting noise (one unit is
/// 1 / sqrt(count)) above the line fitted to the bins below it is where related pairs
/// begin.
const BEND_SIGMAS: f64 = 2.0;

/// Slack added to the bend test, in ln count, so a bin one region above the line at large
/// counts does not end the fit.
const BEND_SLACK: f64 = 0.05;

/// The line fitted to ln(regions in the bin at score S) against S, and where it was read.
/// Scores here are bin indices, not nats; the caller converts.
#[derive(Debug, Clone, PartialEq)]
pub struct ScoreFit {
    /// Minus the fitted slope, per bin. Becomes r_database once divided by the bin width.
    pub lambda: f64,
    /// The line's value at score 0: ln(K L N (1 - e^-lambda)). Becomes K once L, N and
    /// the bin width are divided out.
    pub ln_intercept: f64,
    /// First bin the line was fitted on.
    pub score_lo: i64,
    /// Last bin the line was fitted on, inclusive.
    pub score_hi: i64,
    /// First bin above the fit that sat above the line; None when the fit ran out of
    /// counts first.
    pub bend_score: Option<i64>,
    /// Root mean square of the fit residuals in ln count.
    pub rms_residual: f64,
    /// The bins the line was fitted on and their regions.
    pub window: Vec<(i64, u64)>,
    /// Regions with score >= s for every bin s, the curve the fit was read from.
    pub survival: Vec<(i64, u64)>,
    /// The reference curve when the fit stopped against one
    /// (`fit_scores_with_reference`); empty otherwise.
    pub reference_survival: Vec<(i64, u64)>,
    /// Minus the reference curve's slope over the same window, per bin; None without a
    /// reference.
    pub reference_lambda: Option<f64>,
}

impl ScoreFit {
    /// No line and no counts, for a closed-form record made where no line could be fitted.
    pub(crate) fn no_line() -> Self {
        Self {
            lambda: 0.0,
            ln_intercept: 0.0,
            score_lo: 0,
            score_hi: 0,
            bend_score: None,
            rms_residual: 0.0,
            window: Vec::new(),
            survival: Vec::new(),
            reference_survival: Vec::new(),
            reference_lambda: None,
        }
    }
}

/// Regions counted per score bin. Bin s holds every score in [s, s + 1), scores being in
/// units of `BIN_WIDTH`; a fractional score falls into the bin below.
///
/// Everything the fit reads is a count per bin, so a calibration counts its regions into
/// this as it finds them rather than keeping every score. It holds one entry per bin used,
/// a few hundred, however many regions the calibration queries meet: under cys2 on a full
/// Swiss-Prot that is billions.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ScoreBins(BTreeMap<i64, u64>);

impl ScoreBins {
    /// Count one region's score. A score that is not finite is left out: `as i64` would
    /// saturate it to the end of the integer range and `per_bin` would try to span that.
    /// A finite score past about 9e18 saturates the same way and is not stopped here;
    /// `per_bin` allocates one entry for every bin from the lowest to the highest used.
    pub fn add(&mut self, score: f64) {
        if score.is_finite() {
            *self.0.entry(score.floor() as i64).or_insert(0) += 1;
        }
    }

    /// Both sets of counts in one, for counts made in parallel.
    #[must_use]
    pub fn merge(self, other: Self) -> Self {
        let (mut into, from) =
            if self.0.len() >= other.0.len() { (self, other) } else { (other, self) };
        for (bin, count) in from.0 {
            *into.0.entry(bin).or_insert(0) += count;
        }
        into
    }

    /// Regions in one bin.
    fn count(&self, bin: i64) -> u64 {
        self.0.get(&bin).copied().unwrap_or(0)
    }

    /// Regions counted.
    pub fn n_regions(&self) -> u64 {
        self.0.values().sum()
    }

    /// Regions with score exactly s (in the bin s), for every s from the lowest bin used to
    /// the highest, empty bins included as 0.
    pub fn per_bin(&self) -> Vec<(i64, u64)> {
        let (Some((&lo, _)), Some((&hi, _))) = (self.0.first_key_value(), self.0.last_key_value())
        else {
            return Vec::new();
        };
        (lo..=hi).map(|s| (s, self.0.get(&s).copied().unwrap_or(0))).collect()
    }

    /// Regions with score >= s, for every s from the lowest bin used to the highest.
    pub fn survival(&self) -> Vec<(i64, u64)> {
        let mut running = 0u64;
        let mut out: Vec<(i64, u64)> = self
            .per_bin()
            .into_iter()
            .rev()
            .map(|(s, c)| {
                running += c;
                (s, running)
            })
            .collect();
        out.reverse();
        out
    }
}

impl FromIterator<f64> for ScoreBins {
    fn from_iter<I: IntoIterator<Item = f64>>(scores: I) -> Self {
        let mut bins = Self::default();
        for score in scores {
            bins.add(score);
        }
        bins
    }
}

/// Count of regions with score >= s for every integer s from the smallest to the largest
/// score in `scores`; see `ScoreBins::survival`.
pub fn survival_counts(scores: &[f64]) -> Vec<(i64, u64)> {
    scores.iter().copied().collect::<ScoreBins>().survival()
}

/// Count of regions with score exactly s (fractional scores in the bin below), for every
/// integer s from the smallest to the largest score in `scores`; see `ScoreBins::per_bin`.
pub fn bin_counts(scores: &[f64]) -> Vec<(i64, u64)> {
    scores.iter().copied().collect::<ScoreBins>().per_bin()
}

/// The bin of x in [0, `BIN_WIDTH`). It collects every region that has no score: a pair
/// with no positive lambda leaves `ka_bits` at 0, and a negative score is rounded up to
/// 0. Pairs whose lambda is small but positive land here too, since x = lambda S
/// stays near zero however long the region is. None of these say how scores decay, so
/// this bin is barred from being the peak; see `tail_bins`.
const DEGENERATE_BIN: i64 = 0;

/// The bins above the most populated one, not counting `DEGENERATE_BIN`. Below the peak
/// sit the bare seeds and the pairs whose lambda is small; the Karlin-Altschul tail is
/// what comes after it.
///
/// Bin 0 is often the tallest bin. Taken as the peak, it puts the whole rising side of
/// the real peak into the fit, and the line is then read off bins that are climbing
/// rather than falling: the slope can come out positive, and the fit is refused, or the
/// window lands far up the flattened tail.
fn tail_bins(bins: &[(i64, u64)]) -> Vec<(i64, u64)> {
    let peak = bins
        .iter()
        .enumerate()
        .filter(|(_, b)| b.0 != DEGENERATE_BIN)
        .max_by_key(|(_, b)| b.1)
        .map(|(i, _)| i);
    match peak {
        Some(peak) => bins[peak + 1..].to_vec(),
        None => Vec::new(),
    }
}

/// Least squares of ln count on score over `points`; returns (slope, intercept).
///
/// Under the model ln(count at score s) = ln(K L N (1 - e^-w)) - r_database s, so the two
/// numbers map onto the two constants: minus the slope is r_database (the factor on every
/// pair's closed-form lambda), and the intercept, once L, N and the bin width w are
/// divided out, is K (Altschul & Gish 1996; Pearson 1998).
fn line_through(points: &[(i64, u64)]) -> (f64, f64) {
    let n = points.len() as f64;
    let (sx, sy) =
        points.iter().fold((0.0, 0.0), |(sx, sy), &(s, c)| (sx + s as f64, sy + (c as f64).ln()));
    let (mx, my) = (sx / n, sy / n);
    let (sxx, sxy) = points.iter().fold((0.0, 0.0), |(sxx, sxy), &(s, c)| {
        let dx = s as f64 - mx;
        (sxx + dx * dx, sxy + dx * ((c as f64).ln() - my))
    });
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    (slope, my - slope * mx)
}

fn rms_residual(points: &[(i64, u64)], slope: f64, intercept: f64) -> f64 {
    let ss: f64 = points
        .iter()
        .map(|&(s, c)| {
            let r = (c as f64).ln() - (intercept + slope * s as f64);
            r * r
        })
        .sum();
    (ss / points.len() as f64).sqrt()
}

/// Fit ln(regions with score S) against S, stopping below the related pairs.
///
/// Bins with fewer than `MIN_BIN_COUNT` regions are ignored, and so is everything up to and
/// including the most populated bin other than `DEGENERATE_BIN`: below it sit the bare
/// seeds and the pairs whose lambda is small. Starting from the next `MIN_FIT_POINTS` bins, the line is extended one
/// bin at a time upward and a bin joins
/// while its ln count is within `BEND_SIGMAS / sqrt(count) + BEND_SLACK` above the line
/// fitted so far (below it is fine: the seed requirement makes the true curve concave).
/// The first bin above that is where homologs start to show and where the fit stops. The
/// line is then read off the highest `FIT_WINDOW` bins that made it in, the ones nearest
/// the scores that decide a hit. None when fewer than `MIN_FIT_POINTS` bins qualify.
pub fn fit_scores(scores: &[f64]) -> Option<ScoreFit> {
    fit_bins(&scores.iter().copied().collect(), i64::MIN)
}

/// The bin that holds the score of one matching k-mer, `ksize` times `lambda`, in units of
/// `BIN_WIDTH`. `lambda` is the one at the database's match probability. A region holds at
/// least one k-mer, so its raw score is at least `ksize`; it lands in a lower bin only when
/// its own pair's lambda is smaller, which pairs with a skewed composition have.
pub fn one_kmer_bin(ksize: u32, lambda: f64) -> i64 {
    (f64::from(ksize) * lambda / BIN_WIDTH).floor() as i64
}

/// `fit_scores` on scores already counted per bin, leaving out the bins below `lowest_bin`.
/// The survival curve keeps every bin.
pub fn fit_bins(bins: &ScoreBins, lowest_bin: i64) -> Option<ScoreFit> {
    let usable: Vec<(i64, u64)> = tail_bins(&bins.per_bin())
        .into_iter()
        .filter(|&(s, c)| s >= lowest_bin && c >= MIN_BIN_COUNT)
        .collect();
    if usable.len() < MIN_FIT_POINTS {
        return None;
    }
    let mut accepted = MIN_FIT_POINTS;
    let mut bend_score = None;
    while accepted < usable.len() {
        let (slope, intercept) = line_through(&usable[..accepted]);
        let (s, c) = usable[accepted];
        let excess = (c as f64).ln() - (intercept + slope * s as f64);
        if excess > BEND_SIGMAS / (c as f64).sqrt() + BEND_SLACK {
            bend_score = Some(s);
            break;
        }
        accepted += 1;
    }
    let window = &usable[accepted.saturating_sub(FIT_WINDOW)..accepted];
    let (slope, ln_intercept) = line_through(window);
    if slope >= 0.0 {
        return None;
    }
    Some(ScoreFit {
        lambda: -slope,
        ln_intercept,
        score_lo: window[0].0,
        score_hi: window[window.len() - 1].0,
        bend_score,
        rms_residual: rms_residual(window, slope, ln_intercept),
        window: window.to_vec(),
        survival: bins.survival(),
        reference_survival: Vec::new(),
        reference_lambda: None,
    })
}

/// Bins the ratio baseline is fitted on: the lowest usable ones, where real and shuffled
/// sequences agree best (on SCOPe40 their slopes differ by 1% over scores 20 to 27).
const REFERENCE_BASE: usize = 8;

/// Fit ln(regions with score S) against S for `scores`, stopping where the curve starts to
/// rise relative to `reference`, the same queries shuffled.
///
/// The single-curve test in `fit_scores` sees a step. Relatives below 40% identity come
/// in as a ramp: on SCOPe40 the real-sequence slope falls away from the shuffled one from
/// score 32 while the step test fires at 40. Here the ratio ln(count) - ln(reference count)
/// is taken per bin; a line through its lowest `REFERENCE_BASE` usable bins is the
/// baseline (a constant ratio is a K difference, a gentle slope is sequence structure),
/// and a bin joins while its ratio is within `BEND_SIGMAS` units of counting noise
/// plus `BEND_SLACK` of that baseline. The seed requirement bends the reference curve at
/// low scores the same way it bends the real one, so the ratio cancels that bend too,
/// which the step test could not.
/// The line is then read off the highest `FIT_WINDOW` accepted bins, as in `fit_scores`.
pub fn fit_scores_with_reference(scores: &[f64], reference: &[f64]) -> Option<ScoreFit> {
    fit_bins_with_reference(
        &scores.iter().copied().collect(),
        &reference.iter().copied().collect(),
        i64::MIN,
    )
}

/// `fit_scores_with_reference` on scores already counted per bin, leaving the bins below
/// `lowest_bin` out of the line and out of the baseline. The survival curves keep every bin.
///
/// `FitFrom::OneKmer` passes `one_kmer_bin`. Below it real sequences can have up to 1.9 times the
/// regions of their shuffled copies, a ratio that falls with the score and then levels off
/// (`polarity4` at k = 13 on E. coli). A baseline fitted on the falling part takes the
/// level part for related pairs and ends the fit below one k-mer.
pub fn fit_bins_with_reference(
    bins: &ScoreBins,
    reference: &ScoreBins,
    lowest_bin: i64,
) -> Option<ScoreFit> {
    let reference_bins: std::collections::HashMap<i64, u64> =
        reference.per_bin().into_iter().collect();
    let usable: Vec<(i64, u64, u64)> = tail_bins(&bins.per_bin())
        .into_iter()
        .filter_map(|(s, c)| {
            let r = *reference_bins.get(&s)?;
            (s >= lowest_bin && c >= MIN_BIN_COUNT && r >= MIN_BIN_COUNT).then_some((s, c, r))
        })
        .collect();
    if usable.len() < MIN_FIT_POINTS {
        return None;
    }
    let ratio = |&(s, c, r): &(i64, u64, u64)| (s as f64, (c as f64).ln() - (r as f64).ln());
    let base: Vec<(f64, f64)> = usable.iter().take(REFERENCE_BASE).map(ratio).collect();
    let (slope, intercept) = line_through_f64(&base);
    let mut accepted = base.len();
    let mut bend_score = None;
    while accepted < usable.len() {
        let (s, c, r) = usable[accepted];
        let (x, y) = ratio(&usable[accepted]);
        let sigma = (1.0 / c as f64 + 1.0 / r as f64).sqrt();
        if y - (intercept + slope * x) > BEND_SIGMAS * sigma + BEND_SLACK {
            bend_score = Some(s);
            break;
        }
        accepted += 1;
    }
    let window: Vec<(i64, u64)> = usable[accepted.saturating_sub(FIT_WINDOW)..accepted]
        .iter()
        .map(|&(s, c, _)| (s, c))
        .collect();
    let reference_window: Vec<(i64, u64)> = usable[accepted.saturating_sub(FIT_WINDOW)..accepted]
        .iter()
        .map(|&(s, _, r)| (s, r))
        .collect();
    let (slope, ln_intercept) = line_through(&window);
    if slope >= 0.0 {
        return None;
    }
    Some(ScoreFit {
        lambda: -slope,
        ln_intercept,
        score_lo: window[0].0,
        score_hi: window[window.len() - 1].0,
        bend_score,
        rms_residual: rms_residual(&window, slope, ln_intercept),
        survival: bins.survival(),
        reference_survival: reference.survival(),
        reference_lambda: Some(-line_through(&reference_window).0),
        window,
    })
}

/// Least squares of y on x; returns (slope, intercept).
fn line_through_f64(points: &[(f64, f64)]) -> (f64, f64) {
    let n = points.len() as f64;
    let (mx, my) =
        (points.iter().map(|p| p.0).sum::<f64>() / n, points.iter().map(|p| p.1).sum::<f64>() / n);
    let (sxx, sxy) = points.iter().fold((0.0, 0.0), |(sxx, sxy), &(x, y)| {
        (sxx + (x - mx) * (x - mx), sxy + (x - mx) * (y - my))
    });
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    (slope, my - slope * mx)
}

/// Karlin-Altschul K for +1 / -penalty scoring with match probability `match_prob` (`u`
/// in the explainer), counting every
/// high-scoring segment of an ungapped comparison (no seed requirement, no give-up margin).
///
/// When the only positive score is +1 every ascending ladder step of the random walk is
/// exactly 1, and K has the closed form E[X e^(lambda X)] (1 - e^-lambda), with
/// E[X e^(lambda X)] = H / lambda (Karlin & Altschul 1990, PNAS 87:2264; this is the
/// `high == 1` branch of BLAST's BlastKarlinLHtoK). For match_prob = 0.3, penalty 1 it
/// reduces to
/// the textbook (q - p)^2 / q = 0.2286. The lattice argument needs a whole-number penalty;
/// any other penalty returns None. None also when no positive lambda exists.
pub fn karlin_altschul_k_theory(match_prob: f64, penalty: f64) -> Option<f64> {
    if penalty <= 0.0 || penalty.fract() != 0.0 {
        return None;
    }
    let lambda = karlin_altschul_lambda(match_prob, penalty);
    if lambda <= 0.0 {
        return None;
    }
    let mismatch_prob = 1.0 - match_prob;
    let mean_score_tilted =
        match_prob * lambda.exp() - penalty * mismatch_prob * (-penalty * lambda).exp();
    Some(mean_score_tilted * (1.0 - (-lambda).exp()))
}

/// Which E-value a region's `region_evalue` is, written in `region_evalue_source`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EvalueSource {
    /// `region_ka_evalue` of one extended region whose own pr_same gives a positive lambda,
    /// in a search with a K: K exp(-lambda S) times m n, n the database's residues, or times
    /// the places counted with `KaArea::ScoreLength`.
    Ka,
    /// `region_ka_evalue` of a chain of extended regions: the sum P-value times the number
    /// of targets (see `search::chain_regions`). Close to `Ka` on the same evidence, not
    /// equal.
    KaChain,
    /// `region_run_evalue` times the step factor, (1 - pr_same) / ln(1 / pr_same)
    /// (`run_evalue_step`).
    RunStep,
}

/// Expected number of runs of at least `run_length` class-identical positions between an
/// unrelated query of `m` residues and a database of `n` residues in `n_targets` sequences:
///
/// E_run = pr_same^run_length ((1 - pr_same) m n + n_targets (m - 1) + n)
///
/// `pr_same` is the chance that one query position and one target position fall in the
/// same class, counted from the region (`search::region_pr_same`). A run is
/// counted once, where it starts. Inside a diagonal a run starts where the position before
/// it disagrees, chance 1 - pr_same, which gives the first term: the Karlin-Altschul
/// E-value for +1 per match with no mismatch allowed, with lambda ln(1 / pr_same) and K
/// 1 - pr_same. The first position of a diagonal has no position before it, so a run can
/// start there with no disagreement; a query of m residues against a target of t has
/// m + t - 1 diagonals, n_targets (m - 1) + n over the database. That second term is small
/// for ordinary pr_same and takes over as pr_same nears 1, where almost no position inside
/// a diagonal starts a run but every diagonal still holds one. Counting every cell of the
/// grid as a possible start, including the last L - 1 of each diagonal, makes the value a
/// little high, never low. Positions are drawn independently, so real proteins, whose
/// classes repeat in patterns, give more long runs than this predicts.
pub fn run_evalue(pr_same: f64, run_length: u32, m: f64, n: f64, n_targets: f64) -> f64 {
    let starts = (1.0 - pr_same) * m * n + n_targets * (m - 1.0) + n;
    starts * pr_same.powi(run_length as i32)
}

/// The mid-p run E-value, from the run E-value `e_run` (`run_evalue`) at `pr_same`: the
/// average of the expected counts of runs of at least `run_length` and of more than
/// `run_length`:
///
/// E_mid = E_run (1 + pr_same) / 2
///
/// Run lengths are whole numbers, and each extra position multiplies `run_evalue` by
/// `pr_same`. So the runs that pass a cut `E_run <= x` have E-values anywhere from
/// `pr_same x` to `x`, and fewer than `x` chance runs get through: on dipeptide-shuffled
/// decoys at hp_lehninger2 k=15, 157 query-target pairs pass `E_run <= 10` where 240 would
/// be calibrated. The mid-p value (Lancaster 1961) puts the cut halfway along that step.
/// It moves the count toward calibrated but does not reach it everywhere, and it can
/// overshoot (gbmr4 at E <= 1): see `region_run_evalue_on_2mer_shuffled_decoys`.
pub fn run_evalue_midp(e_run: f64, pr_same: f64) -> f64 {
    e_run * (1.0 + pr_same) / 2.0
}

/// The step factor, which corrects the run E-value for run lengths being whole numbers:
///
/// step factor = (1 - pr_same) / ln(1 / pr_same)
///
/// Each extra position multiplies `run_evalue` by `pr_same`, so the runs that pass a cut
/// `E_run <= x` have E-values anywhere from `pr_same x` up to `x`. Averaged over where the
/// cut falls in that step (evenly on a log scale), the chance runs that pass number
/// `step factor x`, not `x`: a cut at 10 passes 7.2 with two equal classes, where the step
/// factor is 0.72 (pr_same 0.50). It is
/// 0.66 at gbmr4 (0.41, its pr_same with Swiss-Prot's residue frequencies) and 0.33 at
/// protein20 (0.060), so without it the same cutoff passes a different number of chance runs
/// in each alphabet. 1 at pr_same = 1, the limit.
pub fn run_step_factor(pr_same: f64) -> f64 {
    debug_assert!(pr_same > 0.0, "pr_same must be positive, got {pr_same}");
    let one_minus = 1.0 - pr_same;
    if one_minus < 1e-12 {
        return 1.0;
    }
    one_minus / -pr_same.ln()
}

/// The run E-value `e_run` (`run_evalue`) times the step factor, `run_step_factor(pr_same)`.
/// This is `region_evalue` for a region with no Karlin-Altschul E-value; `region_run_evalue`
/// keeps the plain value. What holds is an average: over where a cut falls in one step, the
/// chance runs that pass `run_evalue_step <= x` number `x`. One set of proteins can still be
/// off. On the decoy test (`region_run_evalue_on_2mer_shuffled_decoys`: the 25 BCL-2-like
/// test proteins searched against 500 dipeptide-shuffled decoys, each query's own 20 left
/// out) with Pr(same) from the two whole proteins, 216, 259 and 274 pairs pass
/// E <= 10 under hp_lehninger2, gbmr4 and protein20, where 240 is calibrated; at E <= 1,
/// gbmr4 and protein20 pass 40 and 42, where 24 is: 1.7 and 1.8 times calibrated. The most
/// at E <= 1 or 10 in that test is 49 at protein20 with Pr(same) from `region-database`, 2.0
/// times; at E <= 0.1 the counts are small (at most 6, where 2.4 is calibrated). See
/// `region_run_evalue_on_2mer_shuffled_decoys`.
pub fn run_evalue_step(e_run: f64, pr_same: f64) -> f64 {
    e_run * run_step_factor(pr_same)
}

/// The mismatch penalty and give-up margin a search extends with when it is not given
/// `--extend-mismatch-penalty`: those of a fit stored in the index, so the search needs no
/// fit of its own. With `xdrop` given, only fits for that give-up margin count. Among the
/// fits that count, the one at `DEFAULT_MISMATCH_PENALTY` wins, then the first stored.
/// None when no fit counts, and the search then keeps regions exact.
pub fn scoring_from_stored_fits(
    fits: &[KaCalibration],
    xdrop: Option<f64>,
) -> Option<ExtensionScoring> {
    let mut usable = fits.iter().map(|f| f.scoring).filter(|s| xdrop.is_none_or(|x| s.xdrop == x));
    let first = usable.next()?;
    Some(if first.mismatch_penalty == DEFAULT_MISMATCH_PENALTY {
        first
    } else {
        usable.find(|s| s.mismatch_penalty == DEFAULT_MISMATCH_PENALTY).unwrap_or(first)
    })
}

/// Which sequences are searched to fit r_database and K: the database sequences
/// themselves (`Database`), or decoys made from them (`Shuffled`, `ShuffledDipeptide`,
/// `Reversed`). A decoy keeps some of a real protein's make-up, such as its composition
/// or how often a hydrophobic residue follows another, and loses its relatives in the
/// database, so the regions it finds are chance matches.
///
/// What each choice keeps and loses, and what it does to the fit, is measured in
/// `docs/evalue.md` and drawn in `docs/images/ka_fit_grid_nulls_by_database.png` (every
/// null against SCOPe40, a Swiss-Prot sample and a UniRef50 sample) and
/// `docs/images/ka_fit_scope40_four_nulls.png`. In short: on SCOPe40 domains the three
/// scrambled nulls agree (r_database 1.04) and real domains give 0.95; on the Swiss-Prot
/// sample real sequences give 0.88, a plain shuffle 0.99, and keeping dipeptides pulls the
/// shuffle to 0.95, so hydrophobic runs alone explain about two fifths of the gap.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, clap::ValueEnum)]
pub enum DecoyNull {
    /// Database sequences as they are, searched against the index. Everything real stays
    /// in; the fit stops where the counts start to rise above the same queries shuffled,
    /// which are searched alongside as the reference (Altschul's tutorial, approach i;
    /// Collins et al. 1988; Pearson 1998). Costs two calibration searches.
    Database,
    /// Each query is a database sequence with its residues shuffled: the independent-letter
    /// model BLAST's tables are fitted on (Altschul & Gish 1996). Too easy a null on real
    /// proteins, whose hydrophobic runs and helix and strand periodicity a shuffle destroys.
    Shuffled,
    /// Each query is a database sequence shuffled so that every dipeptide (each pair of
    /// neighbouring residues) occurs as often as in the original (Altschul & Erickson 1985;
    /// sampled as a random Eulerian path, Kandel et al. 1996, the uShuffle k = 2 method).
    /// Keeps the rate at which a hydrophobic residue follows a hydrophobic one, and with it
    /// the lengths of hydrophobic runs. The default reference: the set a `Database` fit
    /// stops against. Not the default null to fit on: it loses the helix and strand repeat
    /// that unrelated real proteins share, so a line fitted to it falls too fast and makes
    /// E-values too small (2 to 4 times on Swiss-Prot at x = 15 to 25), letting unrelated
    /// hits pass as significant. See "Why the E-values are fitted on real sequences" in
    /// `docs/evalue.md`.
    #[default]
    ShuffledDipeptide,
    /// Each query is a database sequence read back to front. In a hydrophobic/polar
    /// alphabet a helix or a strand reads much the same backwards, so reversed family
    /// members still match the query one element at a time; a check, not a null to fit on.
    Reversed,
}

impl std::fmt::Display for DecoyNull {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            DecoyNull::Database => write!(f, "database"),
            DecoyNull::Reversed => write!(f, "reversed"),
            DecoyNull::Shuffled => write!(f, "shuffled"),
            DecoyNull::ShuffledDipeptide => write!(f, "shuffled-dipeptide"),
        }
    }
}

/// The lowest scores a calibration fits its line on (`--ka-fit-from`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, clap::ValueEnum)]
pub enum FitFrom {
    /// Every score bin from the tallest one up.
    #[default]
    EveryScore,
    /// Only bins from the one that holds the score of one matching k-mer.
    /// Lower bins are left out of the line and of the baseline that finds relatives.
    OneKmer,
}

impl FitFrom {
    /// The lowest bin the fit may read, for an index of k-mer size `ksize` whose database
    /// has the closed-form `lambda`.
    pub fn lowest_bin(self, ksize: u32, lambda: f64) -> i64 {
        match self {
            FitFrom::EveryScore => i64::MIN,
            FitFrom::OneKmer => one_kmer_bin(ksize, lambda),
        }
    }
}

/// Deterministic generator for picking calibration queries, so an index built twice from
/// the same FASTA stores the same fit. splitmix64 (Steele, Lea & Flood 2014).
pub struct SplitMix64(u64);

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self(seed)
    }

    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// A uniform index below `n`.
    pub fn below(&mut self, n: usize) -> usize {
        (self.next_u64() % n as u64) as usize
    }

    /// `count` distinct indices below `n` (all of them when `count >= n`), in order.
    pub fn sample_indices(&mut self, n: usize, count: usize) -> Vec<usize> {
        if count >= n {
            return (0..n).collect();
        }
        let mut chosen = std::collections::BTreeSet::new();
        while chosen.len() < count {
            chosen.insert(self.below(n));
        }
        chosen.into_iter().collect()
    }

    /// Fisher-Yates shuffle.
    pub fn shuffle<T>(&mut self, items: &mut [T]) {
        for i in (1..items.len()).rev() {
            let j = self.below(i + 1);
            items.swap(i, j);
        }
    }
}

/// The calibration query built from one database sequence under `null`.
pub fn make_decoy(raw: &str, null: DecoyNull, rng: &mut SplitMix64) -> String {
    match null {
        DecoyNull::Database => raw.to_string(),
        DecoyNull::Reversed => raw.chars().rev().collect(),
        DecoyNull::Shuffled => {
            let mut residues: Vec<char> = raw.chars().collect();
            rng.shuffle(&mut residues);
            residues.into_iter().collect()
        }
        DecoyNull::ShuffledDipeptide => dipeptide_shuffle(raw, rng),
    }
}

/// A uniformly random rearrangement of `raw` with the same dipeptide counts, the same first
/// residue and the same last residue (Kandel, Matias, Unger & Winkler 1996).
///
/// The residues are the vertices of a graph and each neighbouring pair an edge, so a
/// rearrangement with the same dipeptide counts is a path that uses every edge once. Such a
/// path exists when the edges that leave each vertex for the last time form a tree pointing
/// at the final residue. That tree is drawn with Wilson's loop-erased random walk, weighted
/// by edge multiplicity, which is the distribution the theorem needs; the other edges out
/// of each vertex are then shuffled and the path is walked from the first residue.
pub fn dipeptide_shuffle(raw: &str, rng: &mut SplitMix64) -> String {
    let bytes = raw.as_bytes();
    // Residues are bytes here. A multi-byte character would be split into edges that the
    // path could reassemble into invalid UTF-8, so anything but ASCII is left as it is.
    if bytes.len() < 3 || !raw.is_ascii() {
        return raw.to_string();
    }
    let last = bytes[bytes.len() - 1];
    // Outgoing edges per residue, as the residue they lead to, in sequence order.
    let mut out: [Vec<u8>; 256] = std::array::from_fn(|_| Vec::new());
    for pair in bytes.windows(2) {
        out[pair[0] as usize].push(pair[1]);
    }
    let next = last_edges(&out, last, rng);
    for (v, edges) in out.iter_mut().enumerate() {
        if edges.is_empty() {
            continue;
        }
        if v as u8 != last {
            let target = next[v];
            let pos = edges.iter().position(|&t| t == target).expect("last edge is an edge");
            edges.swap_remove(pos);
            rng.shuffle(edges);
            edges.push(target);
        } else {
            rng.shuffle(edges);
        }
    }
    let mut cursor = [0usize; 256];
    let mut path = Vec::with_capacity(bytes.len());
    let mut v = bytes[0];
    path.push(v);
    for _ in 1..bytes.len() {
        let t = out[v as usize][cursor[v as usize]];
        cursor[v as usize] += 1;
        path.push(t);
        v = t;
    }
    String::from_utf8(path).expect("a rearrangement of ASCII residues")
}

/// Wilson's algorithm: for every residue with outgoing edges (other than `root`), the edge
/// it leaves by for the last time, drawn as a random spanning tree pointing at `root`.
fn last_edges(out: &[Vec<u8>; 256], root: u8, rng: &mut SplitMix64) -> [u8; 256] {
    let mut next = [0u8; 256];
    let mut in_tree = [false; 256];
    in_tree[root as usize] = true;
    for start in 0..256usize {
        if out[start].is_empty() || in_tree[start] {
            continue;
        }
        let mut u = start;
        while !in_tree[u] {
            let edges = &out[u];
            next[u] = edges[rng.below(edges.len())];
            u = next[u] as usize;
        }
        let mut u = start;
        while !in_tree[u] {
            in_tree[u] = true;
            u = next[u] as usize;
        }
    }
    next
}

/// The warning a caller should print when the related pairs left the fit fewer bins than
/// `FIT_WINDOW`: the slope is then read from the seed end of the curve, where the seed
/// requirement still shapes it. None for a fit with the full window, and for closed-form
/// constants, which no line gave.
pub fn short_fit_warning(fit: &KaCalibration, source: ConstantsSource) -> Option<String> {
    let short = source == ConstantsSource::Fitted && fit.n_fit_points() < FIT_WINDOW as i64;
    short.then(|| {
        format!(
            "WARNING: the fit has only {} bins (x {:.1}..{:.1}) below the relatives at x {}. \
             Related sequences are dense in this database; the slope is read close to the \
             seed. More --ka-queries gives a second opinion.",
            fit.n_fit_points(),
            fit.x_range().0,
            fit.x_range().1,
            fit.bend_score
                .map_or("none".to_string(), |b| format!("{:.1}", b as f64 * fit.bin_width))
        )
    })
}

/// Fit r_database and K on `settings.n_queries` calibration queries of the index just
/// built, or take their closed form when `settings.constants` says so, and store them in the
/// index with where they came from (`KaConstantsRecord`). Also prints the closed-form lambda and K for the
/// database's own composition, so the effect of the seed requirement and of real sequence
/// structure on each is visible. Each region's Pr(same) is counted the way the index's
/// stored rule (`ProteomeIndex::pr_same_rule`) says, so a search with the same rule can use
/// the fit. Under `region-database` the class composition is counted and stored first when
/// the index lacks it; under the other rules nothing is counted. Refused on an index whose
/// rule this version does not know. `survival_out` gets the curve the fit was read from.
pub fn calibrate_index(
    index: ProteomeIndex,
    settings: KaCalibrationSettings,
    survival_out: Option<&std::path::Path>,
) -> IndexResult<()> {
    let KaCalibrationSettings { scoring, null, reference, n_queries, area, .. } = settings;
    let ExtensionScoring { mismatch_penalty, xdrop } = scoring;
    eprintln!(
        "Fitting r_database and K on {n_queries} {null} sequences (mismatch penalty {mismatch_penalty}, give-up margin {xdrop}){}...",
        if null == DecoyNull::Database {
            format!("; the fit stops where their counts rise above the same sequences {reference}")
        } else {
            String::new()
        }
    );
    let mut searcher = ProteinSearcher::new(index)?;
    let Some(rule) = searcher.index_pr_same_rule() else {
        return Err(crate::index::unknown_rule_error(searcher.index().path()));
    };
    if rule == crate::search::PrSameScope::RegionDatabase {
        searcher.ensure_database_composition()?;
    }
    searcher.set_pr_same_scope(rule)?;
    let source = if searcher.index().stores_pr_same_rule()? {
        "the rule stored in the index"
    } else {
        "no rule stored; read as region"
    };
    eprintln!("  Pr(same class) from: {rule} ({source})");
    if area == KaArea::ScoreLength {
        searcher.ensure_sequence_lengths()?;
    }
    let report = searcher.calibrate_ka(settings)?;
    let theory_k = karlin_altschul_k_theory(report.match_probability, mismatch_penalty)
        .map_or("none".to_string(), |k| format!("{k:.4}"));
    eprintln!(
        "  Closed form at the database's own match probability {:.3}: K {theory_k} (independent positions, no seed, one lambda for every pair)",
        report.match_probability
    );
    match &report.fitted {
        Some(fit) => {
            let constants = report.constants;
            eprintln!("  {}", constants.log_line(fit.ka_params()));
            eprintln!("  {}", KaSource::Fitted(Box::new(fit.clone()), constants));
            if let Some(warning) = short_fit_warning(fit, constants.constants_source) {
                eprintln!("  {warning}");
            }
            eprintln!("  {}", fitted_area_line(area, report.score_length.is_some()));
            // Store before writing the CSV, so a bad output path cannot throw away the fit.
            let index = searcher.index();
            let ell = report.score_length.as_ref().map(|s| s.ell.clone());
            index.put_ka_calibration(
                fit,
                &[index.ka_constants_entry(constants)?, index.ka_area_pair(fit, ell)?],
            )?;
            eprintln!(
                "  Stored in the index for --extend-mismatch-penalty {mismatch_penalty} \
                 --extend-xdrop {xdrop} --pr-same-from {rule}"
            );
            if let Some(path) = survival_out {
                write_survival_csv(path, fit, &report, rule).map_err(|e| {
                    anyhow::anyhow!("could not write --ka-survival-out {}: {e}", path.display())
                })?;
                eprintln!("  Survival curve written to {}", path.display());
            }
        }
        None => {
            let kept = searcher.index().ka_calibration(scoring)?;
            eprintln!("  {}", refused_fit_message(&report, kept.is_none()));
            if let Some(earlier) = kept {
                let constants = searcher.index().ka_constants(&earlier)?;
                eprintln!(
                    "  The index keeps the calibration it already had for this penalty and \
                           give-up margin, and a search will use it:"
                );
                eprintln!("  {}", constants.log_line(earlier.ka_params()));
                eprintln!("  {}", KaSource::Index(Box::new(earlier), constants));
            }
        }
    }
    Ok(())
}

/// The line of the index log that says how places are counted in the fit just made: `asked`,
/// or `residues` when a `score-length` fit could not be made (`has_ell` is false).
fn fitted_area_line(asked: KaArea, has_ell: bool) -> String {
    match (asked, has_ell) {
        (KaArea::ScoreLength, true) => format!(
            "Search area: {asked} (E-values count the places where a chance region of the same \
             score fits)"
        ),
        (KaArea::ScoreLength, false) => format!(
            "Search area: residues ({asked} was asked for, but the regions counted per place it \
             gives do not fall along a line that can be fitted, as with a database of sequences \
             little longer than its chance regions)"
        ),
        (KaArea::Residues, _) => format!("Search area: {asked} (E-values count m x n places)"),
    }
}

/// Why no fit was stored, and which flag to raise. Only the `database` null searches
/// shuffled reference queries, so only it can run out of chance regions. `none_stored`: the
/// index has no earlier fit for this scoring either, so a search has nothing to read.
fn refused_fit_message(report: &KaCalibrationReport, none_stored: bool) -> String {
    let tail = if none_stored {
        "A search will have to fit its own r_database and K or be given --ka-k."
    } else {
        ""
    };
    if report.n_reference_queries == 0 {
        return format!(
            "{} queries gave {} regions, but fewer than {MIN_FIT_POINTS} score bins above the \
             peak hold {MIN_BIN_COUNT} of them, too few to fit; nothing stored. Raise \
             --ka-queries. {tail}",
            report.n_queries, report.n_regions
        )
        .trim_end()
        .to_string();
    }
    format!(
        "{} queries gave {} regions and {} shuffled queries gave {} chance regions, but fewer \
         than {MIN_FIT_POINTS} score bins above the peak hold {MIN_BIN_COUNT} of each, too few \
         to fit; nothing stored. Raise --ka-reference-shuffles when the chance regions are \
         what ran out, --ka-queries when both did. {tail}",
        report.n_queries, report.n_regions, report.n_reference_queries, report.n_reference_regions
    )
    .trim_end()
    .to_string()
}

/// One row per bin of x = lambda S: the count of regions at or above it, the fitted
/// line's count, the reference count, and whether the bin was inside the fit window. With
/// closed-form constants the line is the one they give, and there are no rows when no line
/// could be fitted, since no curve is kept.
/// `rule` is the `--pr-same-from` rule the fit was made with, written in the last column,
/// `pr_same_from`: a search that takes `k` and `r_database` from this file with --ka-k and
/// --ka-r-database must count Pr(same) by the same rule, and `ka_area` must be `residues`,
/// the only count such a search uses. For a `score-length` fit, `mean_region_length` is
/// `EllTable::ell` of the bin and `mean_region_length_from` its `EllSource`.
/// `scripts/plot_ka_survival.py` draws it.
pub fn write_survival_csv(
    path: &std::path::Path,
    fit: &KaCalibration,
    report: &KaCalibrationReport,
    rule: crate::search::PrSameScope,
) -> IndexResult<()> {
    let mut w = csv::Writer::from_path(path)?;
    w.write_record([
        "x",
        "n_regions_at_least",
        "fitted_n_regions_at_least",
        "reference_n_regions_at_least",
        "in_fit",
        "r_database",
        "k",
        "lambda_analytic",
        "match_probability",
        "null",
        "reference",
        "mismatch_penalty",
        "xdrop",
        "n_queries",
        "n_reference_queries",
        "n_reference_regions",
        "query_residues",
        "database_residues",
        "bin_width",
        "pr_same_from",
        "ka_area",
        "mean_region_length",
        "mean_region_length_from",
    ])?;
    let score_length = report.score_length.as_ref();
    let area = if score_length.is_some() { KaArea::ScoreLength } else { KaArea::Residues };
    let by_places = score_length.map(|s| fitted_survival_by_places(fit, &s.places));
    // The fit is a line through ln(regions in the bin at x); its survival is the same line
    // divided by (1 - e^(-r_database w)).
    let per_bin = 1.0 - (-fit.r_database * fit.bin_width).exp();
    let ln_intercept =
        (fit.k * fit.query_residues as f64 * fit.database_residues as f64 * per_bin).ln();
    let reference: std::collections::HashMap<i64, u64> =
        fit.reference_survival.iter().copied().collect();
    for &(bin, count) in &fit.survival {
        let x = bin as f64 * fit.bin_width;
        let fitted = match &by_places {
            Some(fitted) => fitted[&bin],
            None => (ln_intercept - fit.r_database * x).exp() / per_bin,
        };
        w.write_record([
            format!("{x:.3}"),
            count.to_string(),
            // Full precision: the tail of the line is far below 0.001 and is plotted on a
            // log axis.
            fitted.to_string(),
            reference.get(&bin).map_or(String::new(), |r| r.to_string()),
            (fit.score_lo <= bin && bin <= fit.score_hi).to_string(),
            fit.r_database.to_string(),
            fit.k.to_string(),
            fit.lambda_analytic.to_string(),
            fit.match_probability.to_string(),
            fit.null.to_string(),
            fit.reference.map_or(String::new(), |r| r.to_string()),
            fit.scoring.mismatch_penalty.to_string(),
            fit.scoring.xdrop.to_string(),
            fit.n_queries.to_string(),
            report.n_reference_queries.to_string(),
            report.n_reference_regions.to_string(),
            fit.query_residues.to_string(),
            fit.database_residues.to_string(),
            fit.bin_width.to_string(),
            rule.to_string(),
            area.to_string(),
            score_length.map_or(String::new(), |s| s.ell.ell(bin).to_string()),
            score_length.map_or(String::new(), |s| s.ell.source(bin).to_string()),
        ])?;
    }
    w.flush()?;
    Ok(())
}

/// The regions a `score-length` fit expects at or above each bin of `places`: K A_b
/// (1 - e^-a) e^(-a b) added up from the last bin down, a being r_database x bin width. The
/// bins past the last one are added as if they had its number of places.
fn fitted_survival_by_places(
    fit: &KaCalibration,
    places: &[(i64, f64)],
) -> std::collections::HashMap<i64, f64> {
    let per_bin = 1.0 - (-fit.r_database * fit.bin_width).exp();
    let at_or_above = |bin: i64, places: f64| {
        fit.k * places * (-fit.r_database * fit.bin_width * bin as f64).exp()
    };
    let last = places.last().map(|p| p.0);
    let mut running = 0.0;
    places
        .iter()
        .rev()
        .map(|&(bin, a_b)| {
            let share = if Some(bin) == last { 1.0 } else { per_bin };
            running += at_or_above(bin, a_b) * share;
            (bin, running)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::test_fixtures::TEST_BLC2_FASTA;
    use approx::assert_relative_eq;
    use serde_json::{json, Value};

    /// The per-alphabet choices, and the general default for an alphabet without one.
    #[test]
    fn calibration_defaults_by_alphabet() {
        use crate::alphabets::Alphabet::{self, *};
        let area = |alphabet: Alphabet| calibration_defaults(alphabet.to_moltype()).area;
        let residues = [HpLehninger2, HpLehningerCNonpolar2, HpPBotC1stEd2, Gbmr4];
        assert_eq!(residues.map(area), [KaArea::Residues; 4]);
        let by_length = [HpThomasDill2, HpKyteDoolittle2, HpThomasDillNoC2, Protein20, Dayhoff6];
        assert_eq!(by_length.map(area), [KaArea::ScoreLength; 5]);
    }

    /// max(1, m - ell + 1) x max(1, sum of (n_t - ell + 1)+) by hand, for a query of 120
    /// residues against sequences of 100, 50 and 10. At ell = 20 the 10-residue sequence holds
    /// no region: 101 x (81 + 31 + 0). At ell = 1 it is m n.
    ///
    /// A query shorter than ell counts one place, and the database keeps its own: 51 residues
    /// at ell = 60 give 1 x (41 + 0 + 0). The query's places reach 1 at ell = 51 and stay
    /// there. At ell = 200 no sequence holds the region either: 1 x 1. A database too short
    /// for the region leaves the query's places alone: (120 - 110 + 1) x 1.
    #[test]
    fn search_area_by_hand() {
        let lengths = [(10, 1), (50, 1), (100, 1)];
        assert_eq!(search_area(120.0, &lengths, 20.0), 11_312.0);
        assert_eq!(search_area(120.0, &lengths, 1.0), 19_200.0);
        assert_eq!(search_area(51.0, &lengths, 50.0), 2.0 * 52.0);
        assert_eq!(search_area(51.0, &lengths, 51.0), 50.0);
        assert_eq!(search_area(51.0, &lengths, 60.0), 41.0);
        assert_eq!(search_area(51.0, &lengths, 200.0), 1.0);
        assert_eq!(search_area(120.0, &lengths, 110.0), 11.0);
        // Two sequences of one length count twice.
        assert_eq!(search_area(120.0, &[(100, 2)], 20.0), 101.0 * 162.0);
    }

    /// A real chance region: 43 residues at x = 16.319 between a random 51-residue query and the
    /// random E. coli database, `hp_lehninger2`, k = 15. Chance regions with that score are
    /// 62.636 residues long on average, longer than the query, which counts one place. The
    /// 4,178 sequences of 62 and more residues hold 1,346,222 (written here as two lengths with
    /// the same totals), so the database counts 1,346,222 - 4,178 x 61.636 = 1,088,709. With
    /// the K and r_database of that index E is 0.00488. One floor under the product counted one
    /// place in all, and gave 4.5e-9.
    #[test]
    fn query_shorter_than_the_mean_region_keeps_the_database() {
        let (ell, x) = (62.635_593_220_338_98, 16.319_116_5);
        let lengths = [(322, 3_272), (323, 906)];
        assert_eq!(lengths.iter().map(|&(n, c)| u64::from(n) * c).sum::<u64>(), 1_346_222);
        let places = search_area(51.0, &lengths, ell);
        assert_relative_eq!(places, 1_088_708.5, epsilon = 0.1);
        let ka = KaParams { k: 0.009_554_823_167_871_516, r_database: 0.892_957_176_784_297_4 };
        let evalue = ka.evalue_in_places(ka.r_database, x, places);
        assert_relative_eq!(evalue, 0.004_880_5, max_relative = 1e-4);
    }

    /// Bins 20 to 27 with mean lengths 30, 32, ... 44 and 100 regions each, except bin 24,
    /// which has 5, too few: its length is read between bins 23 and 25. Below bin 20 the length
    /// stays 30, above bin 27 it follows the line, 2 residues per bin. Regions above the fit's
    /// top bin are not used.
    #[test]
    fn ell_table_filling() {
        let regions = |above: u32| {
            let mut bins = RegionBins::default();
            for bin in 20..28 {
                let length = 30 + 2 * (bin - 20);
                let count = if bin == 24 { 5 } else { 100 };
                (0..count).for_each(|_| bins.add(bin as f64 + 0.5, length));
            }
            (0..above).for_each(|_| bins.add(28.5, 500));
            bins
        };
        let table = EllTable::new(&regions(0), 20, 27).unwrap();
        for (bin, ell, source) in [
            (10, 30.0, EllSource::Below),
            (20, 30.0, EllSource::Own),
            (24, 38.0, EllSource::Between),
            (27, 44.0, EllSource::Own),
            (30, 50.0, EllSource::Above),
        ] {
            assert_relative_eq!(table.ell(bin), ell, epsilon = 1e-9);
            assert_eq!(table.source(bin), source, "bin {bin}");
        }
        assert_eq!(EllTable::new(&regions(100), 20, 27), Some(table));
        assert_eq!(EllTable::new(&regions(0), 28, 35), None);
        assert_eq!(EllTable::new(&RegionBins::default(), 20, 27), None);
    }

    /// Lengths that fall as the score rises give a flat line, at the mean over the regions.
    #[test]
    fn ell_table_never_falls_above_the_fit() {
        let mut bins = RegionBins::default();
        (0..100).for_each(|_| bins.add(20.5, 40));
        (0..300).for_each(|_| bins.add(21.5, 36));
        let table = EllTable::new(&bins, 20, 21).unwrap();
        assert_relative_eq!(table.ell(22), 37.0, epsilon = 1e-9);
        assert_relative_eq!(table.ell(500), 37.0, epsilon = 1e-9);
    }

    /// Counts made from a known K and r_database, over places that shrink as the score rises,
    /// give both back: count_b = K A_b (1 - e^-a) e^(-a b), a = 0.45 per half-nat bin.
    #[test]
    fn area_fit_recovers_known_line() {
        let places = |bin: i64| 1e9 - 1e7 * bin as f64;
        let points: Vec<(i64, f64, f64)> = (20..28)
            .map(|b| {
                let per_place = 0.02 * (-0.45 * b as f64).exp() * (1.0 - (-0.45f64).exp());
                (b, places(b) * per_place, places(b))
            })
            .collect();
        let fit = fit_area(&points).unwrap();
        assert_relative_eq!(fit.r_database, 0.9, epsilon = 1e-6);
        assert_relative_eq!(fit.k, 0.02, epsilon = 1e-6);
        assert!(fit.rms_residual < 1e-9, "{}", fit.rms_residual);
        // Bins without a region are left out; three bins are too few.
        let empty: Vec<_> = points.iter().map(|&(b, _, a)| (b, 0.0, a)).collect();
        assert_eq!(fit_area(&empty), None);
        assert_eq!(fit_area(&points[..3]), None);
        // Counts that rise with the score are no tail.
        let rising: Vec<_> = points.iter().map(|&(b, _, a)| (b, (b as f64).exp(), a)).collect();
        assert_eq!(fit_area(&rising), None);
    }

    /// E_run = pr_same^L ((1 - pr_same) m n + n_targets (m - 1) + n), worked by hand. A
    /// 300-residue query against 10 targets of 300 residues has 10 x 299 + 3,000 = 5,990
    /// diagonals. Two equal classes at L = 16: (0.5 x 900,000 + 5,990) / 2^16. Four equal
    /// classes at L = 8: (0.75 x 900,000 + 5,990) / 4^8. At pr_same 1 no run starts inside
    /// a diagonal, and every diagonal is one run: 99 + 1,000 = 1,099 for a 100-residue query
    /// against one 1,000-residue target.
    #[test]
    fn test_run_evalue_by_hand() {
        assert_eq!(run_evalue(0.5, 16, 300.0, 3000.0, 10.0), 6.957_855_224_609_375);
        assert_eq!(run_evalue(0.25, 8, 300.0, 3000.0, 10.0), 10.391_082_763_671_875);
        assert_eq!(run_evalue(1.0, 100, 100.0, 1000.0, 1.0), 1099.0);
    }

    /// E_mid = E_run (1 + pr_same) / 2, from the two `run_evalue` values worked by hand in
    /// `test_run_evalue_by_hand`: 6.957... x 0.75 at two equal classes, and 10.391... x 0.625
    /// at four.
    #[test]
    fn test_run_evalue_midp_by_hand() {
        let two = run_evalue(0.5, 16, 300.0, 3000.0, 10.0);
        let four = run_evalue(0.25, 8, 300.0, 3000.0, 10.0);
        assert_eq!(run_evalue_midp(two, 0.5), 5.218_391_418_457_031);
        assert_eq!(run_evalue_midp(four, 0.25), 6.494_426_727_294_922);
    }

    /// step factor = (1 - pr_same) / ln(1 / pr_same), worked by hand: 0.5 / ln 2 at two equal
    /// classes, 0.75 / ln 4 at four. 1 at pr_same = 1 and within 1e-12 of it;
    /// 1e-6 / -ln(0.999999) = 0.9999994999999166 just below.
    /// 0.9393 / ln(1 / 0.0607) = 0.3352 at 0.0607, the mean protein20 Pr(same) of the 25
    /// BCL-2-like test proteins' pairs (Swiss-Prot's residue frequencies give 0.0598).
    #[test]
    fn test_run_step_factor_by_hand() {
        assert_relative_eq!(run_step_factor(0.5), 0.721_347_520_444_481_7, max_relative = 1e-15);
        assert_relative_eq!(run_step_factor(0.25), 0.541_010_640_333_361_3, max_relative = 1e-15);
        assert_eq!(run_step_factor(1.0), 1.0);
        assert_eq!(run_step_factor(1.0 - 1e-13), 1.0);
        assert_relative_eq!(
            run_step_factor(0.999_999),
            0.999_999_499_999_916_6,
            max_relative = 1e-12
        );
        assert_relative_eq!(run_step_factor(0.0607), 0.335_247_382_942_390_4, max_relative = 1e-15);
    }

    /// At a tiny pr_same, 1 - pr_same rounds to 1 and ln(1 / pr_same) = 20 ln 10 =
    /// 46.051701859880914 at 1e-20, so the factor is 1 / 46.0517... = 0.021714724095162590.
    /// The plain -ln(pr_same) keeps every digit there. At 1e-300, ln(1 / pr_same) =
    /// 300 ln 10 = 690.7755278982137, and the factor is 1 / 690.7755... = 0.0014476482730108391.
    #[test]
    fn test_run_step_factor_tiny_pr_same() {
        assert_relative_eq!(run_step_factor(1e-20), 0.021_714_724_095_162_59, max_relative = 1e-15);
        assert_relative_eq!(
            run_step_factor(1e-300),
            1.0 / 690.775_527_898_213_7,
            max_relative = 1e-15
        );
    }

    /// E_step = E_run x step factor, from the two `run_evalue` values of `test_run_evalue_by_hand`
    /// and the two factors of `test_run_step_factor_by_hand`:
    /// 6.957855224609375 x 0.7213475204444817 = 5.019031613883655 at two equal classes and
    /// 10.391082763671875 x 0.5410106403333613 = 5.621686339731075 at four.
    #[test]
    fn test_run_evalue_step_by_hand() {
        let two = run_evalue(0.5, 16, 300.0, 3000.0, 10.0);
        let four = run_evalue(0.25, 8, 300.0, 3000.0, 10.0);
        assert_relative_eq!(run_evalue_step(two, 0.5), 5.019_031_613_883_655, max_relative = 1e-15);
        assert_relative_eq!(
            run_evalue_step(four, 0.25),
            5.621_686_339_731_075,
            max_relative = 1e-15
        );
    }

    /// The exact expected number of runs of at least L on one diagonal of D positions, D >= L,
    /// is pr_same^L (1 + (D - L)(1 - pr_same)): the first position starts a run with no
    /// disagreement before it, and each of the next D - L needs one. Summed over every
    /// diagonal of an m x t grid, it is never above `run_evalue`, which also counts the
    /// last L - 1 positions of each diagonal as starts.
    #[test]
    fn test_run_evalue_never_below_the_exact_count() {
        let exact = |p: f64, l: usize, m: usize, t: usize| -> f64 {
            (0..m + t - 1)
                .map(|d| {
                    // Diagonal d starts at query position max(0, d - (t - 1)).
                    let (q0, t0) = (d.saturating_sub(t - 1), (t - 1).saturating_sub(d));
                    (m - q0).min(t - t0)
                })
                .filter(|&len| len >= l)
                .map(|len| p.powi(l as i32) * (1.0 + (len - l) as f64 * (1.0 - p)))
                .sum()
        };
        for (p, l, m, t) in
            [(0.5, 5, 30, 40), (0.5, 19, 280, 400), (0.95, 20, 30, 40), (1.0, 10, 50, 60)]
        {
            let formula = run_evalue(p, l as u32, m as f64, t as f64, 1.0);
            let truth = exact(p, l, m, t);
            assert!(formula >= truth - 1e-12, "p={p} L={l}: {formula} < {truth}");
        }
        // At a protein's size the extra count is small: 12% at pr_same 0.5, L 19.
        let (formula, truth) = (run_evalue(0.5, 19, 280.0, 400.0, 1.0), exact(0.5, 19, 280, 400));
        assert!(formula / truth < 1.15, "{formula} / {truth}");
    }

    /// No step in pr_same: 0.989 and 0.991 give E-values within 12% of each other, where
    /// dropping the (1 - pr_same) factor above 0.99 used to make them 100 times apart.
    #[test]
    fn test_run_evalue_is_smooth_near_pr_same_one() {
        let below = run_evalue(0.989, 100, 100.0, 1000.0, 1.0);
        let above = run_evalue(0.991, 100, 100.0, 1000.0, 1.0);
        assert!((above / below - 1.0).abs() < 0.12, "{below} vs {above}");
    }

    /// Steps of +1 with probability p and -1 with probability q = 1 - p, p < q. Karlin &
    /// Altschul 1990 (PNAS 87:2264) give lambda as the root of p e^lambda + q e^-lambda = 1,
    /// so e^lambda = q / p, and K = E[X e^(lambda X)] (1 - e^-lambda) when the only positive
    /// step is +1. Written out: E[X e^(lambda X)] = p (q/p) - q (p/q) = q - p and
    /// 1 - e^-lambda = 1 - p/q, so K = (q - p)(q - p) / q. Ewens & Grant, Statistical
    /// Methods in Bioinformatics (2nd ed., 2005), reach the same (q - p)^2 / q for this walk
    /// in their BLAST chapter.
    #[test]
    fn test_k_theory_matches_the_plus_minus_one_random_walk() {
        let (p, q) = (0.3, 0.7);
        let k = karlin_altschul_k_theory(p, 1.0).unwrap();
        assert!((k - (q - p) * (q - p) / q).abs() < 1e-12, "{k}");
    }

    /// Balanced two-class composition (u = 0.5) with penalty 2: the lambda equation
    /// 0.5 e^lambda + 0.5 e^-2lambda = 1 becomes y^3 - 2 y^2 + 1 = 0 in y = e^lambda, whose
    /// root above 1 is the golden ratio phi. Then E[X e^(lambda X)] = u phi - 2 (1 - u) / phi^2
    /// = phi / 2 - 1 / phi^2 and 1 - e^-lambda = 1 - 1 / phi; K is their product, 0.1631.
    /// A simulated 4-million-step walk with these steps gave 458 high-scoring segments where
    /// this K predicts 478.
    #[test]
    fn test_k_theory_balanced_hp_at_penalty_two() {
        let (match_prob, penalty) = (0.5, 2.0);
        let phi = (1.0 + 5f64.sqrt()) / 2.0;
        let expected =
            (match_prob * phi - penalty * (1.0 - match_prob) / (phi * phi)) * (1.0 - 1.0 / phi);
        let k = karlin_altschul_k_theory(match_prob, penalty).unwrap();
        assert!((k - expected).abs() < 1e-12, "{k} vs {expected}");
        assert!((k - 0.1631).abs() < 5e-4, "{k}");
    }

    #[test]
    fn test_k_theory_none_without_positive_lambda_or_whole_penalty() {
        assert_eq!(karlin_altschul_k_theory(2.0 / 3.0, 2.0), None);
        assert_eq!(karlin_altschul_k_theory(0.9, 2.0), None);
        assert_eq!(karlin_altschul_k_theory(0.5, 1.5), None);
        assert_eq!(karlin_altschul_k_theory(0.5, 0.0), None);
    }

    /// Writes the counts a test fits, and the fit it gets, to
    /// `$KMERSEEK_FIGURE_DATA/<test>.json` for `scripts/plot_fit_scores_tests.py`, which
    /// draws them into `docs/images/fit_scores_tests/`. Does nothing when the variable is
    /// unset.
    fn save_for_figure(test: &str, cases: Vec<Value>) {
        let Ok(dir) = std::env::var("KMERSEEK_FIGURE_DATA") else {
            return;
        };
        let record = json!({
            "test": test,
            "min_bin_count": MIN_BIN_COUNT,
            "min_fit_points": MIN_FIT_POINTS,
            "reference_base": REFERENCE_BASE,
            "bend_sigmas": BEND_SIGMAS,
            "bend_slack": BEND_SLACK,
            "cases": cases,
        });
        let path = std::path::Path::new(&dir).join(format!("{test}.json"));
        std::fs::write(path, serde_json::to_string_pretty(&record).unwrap()).unwrap();
    }

    /// One set of scores for `save_for_figure`: its per-bin counts, the reference's, the
    /// lambda the counts were made with (None when they follow no model) and the fit.
    fn figure_case(
        label: &str,
        scores: &[f64],
        reference: &[f64],
        made_with_lambda: Option<f64>,
        fit: Option<&ScoreFit>,
    ) -> Value {
        json!({
            "label": label,
            "bins": bin_counts(scores),
            "reference_bins": bin_counts(reference),
            "made_with_lambda": made_with_lambda,
            "fit": fit.map(|f| json!({
                "lambda": f.lambda,
                "ln_intercept": f.ln_intercept,
                "score_lo": f.score_lo,
                "score_hi": f.score_hi,
                "bend_score": f.bend_score,
                "reference_lambda": f.reference_lambda,
            })),
        })
    }

    /// Drawn in `docs/images/fit_scores_tests/survival_and_bin_counts.png`.
    #[test]
    fn test_survival_counts() {
        assert_eq!(
            survival_counts(&[12.0, 12.0, 13.0, 15.5, 15.0]),
            vec![(12, 5), (13, 3), (14, 2), (15, 2)]
        );
        assert!(survival_counts(&[]).is_empty());
        // Infinite and undefined scores are dropped rather than opening a bin at i64::MAX.
        assert_eq!(
            survival_counts(&[12.0, f64::INFINITY, 13.0, f64::NAN, f64::NEG_INFINITY]),
            vec![(12, 2), (13, 1)]
        );
        assert!(survival_counts(&[f64::INFINITY]).is_empty());
        save_for_figure(
            "survival_and_bin_counts",
            vec![
                figure_case(
                    "12, 12, 13, 15.5, 15",
                    &[12.0, 12.0, 13.0, 15.5, 15.0],
                    &[],
                    None,
                    None,
                ),
                figure_case(
                    "12, inf, 13, NaN, -inf",
                    &[12.0, f64::INFINITY, 13.0, f64::NAN, f64::NEG_INFINITY],
                    &[],
                    None,
                    None,
                ),
            ],
        );
    }

    /// Made-up counts that follow the model exactly: N_SEED regions at score >= SEED_SCORE,
    /// falling as e^(-TRUE_LAMBDA (s - SEED_SCORE)) up to score 30, so each bin holds
    /// N_SEED (1 - e^-TRUE_LAMBDA) e^(-TRUE_LAMBDA (s - SEED_SCORE)) regions. Then a bump
    /// of BUMP extra regions at score 27, standing in for related pairs. The fit reads
    /// TRUE_LAMBDA off the bins below the bump, to within rounding of the counts to whole
    /// regions, and the bump does not reach the bins below it the way it would on the
    /// survival curve.
    ///
    /// Drawn in `docs/images/fit_scores_tests/fit_scores_recovers_slope_and_stops_at_homolog_excess.png`.
    #[test]
    fn test_fit_scores_recovers_slope_and_stops_at_homolog_excess() {
        const N_SEED: f64 = 4000.0;
        const SEED_SCORE: i64 = 12;
        const TRUE_LAMBDA: f64 = 0.4;
        const BUMP: usize = 400;
        let at_least =
            |x: i64| (N_SEED * (-TRUE_LAMBDA * (x - SEED_SCORE) as f64).exp()).round() as i64;
        let mut scores = Vec::new();
        for s in SEED_SCORE..=30 {
            let exactly = (at_least(s) - at_least(s + 1)).max(0) as usize;
            scores.extend(std::iter::repeat_n(s as f64, exactly));
        }
        let clean = fit_scores(&scores).unwrap();
        let clean_scores = scores.clone();
        // Bins 13..=21 hold at least MIN_BIN_COUNT regions; the top FIT_WINDOW of them are
        // the window.
        assert_eq!((clean.score_lo, clean.score_hi, clean.bend_score), (14, 21, None));
        assert!((clean.lambda - TRUE_LAMBDA).abs() < 0.01, "{}", clean.lambda);
        let expected_intercept =
            (N_SEED * (1.0 - (-TRUE_LAMBDA).exp())).ln() + TRUE_LAMBDA * SEED_SCORE as f64;
        assert!((clean.ln_intercept - expected_intercept).abs() < 0.1, "{}", clean.ln_intercept);
        assert!(clean.rms_residual < 0.03, "{}", clean.rms_residual);
        assert_eq!(clean.survival[0], (SEED_SCORE, scores.len() as u64));

        scores.extend(std::iter::repeat_n(27.0, BUMP));
        let bent = fit_scores(&scores).unwrap();
        assert_eq!((bent.score_lo, bent.score_hi, bent.bend_score), (14, 21, Some(27)));
        assert!((bent.lambda - clean.lambda).abs() < 1e-12);
        assert_eq!(bent.survival[0], (SEED_SCORE, scores.len() as u64));
        save_for_figure(
            "fit_scores_recovers_slope_and_stops_at_homolog_excess",
            vec![
                figure_case("model counts", &clean_scores, &[], Some(TRUE_LAMBDA), Some(&clean)),
                figure_case(
                    "model counts + 400 regions at score 27",
                    &scores,
                    &[],
                    Some(TRUE_LAMBDA),
                    Some(&bent),
                ),
            ],
        );
    }

    /// Made-up counts again. Reference: N_SEED e^(-TRUE_LAMBDA (s - SEED_SCORE)) regions at
    /// score >= s. Real: K_RATIO times that (a K difference, a constant ratio) plus related
    /// pairs coming in as a ramp from RAMP_START, RAMP_HEIGHT e^(-RAMP_DECAY (s - RAMP_START))
    /// per bin. A step test would not see a ramp; the ratio test stops two bins after it
    /// starts and the slope is read below it, 4% low from the two ramp bins inside the
    /// window.
    ///
    /// Drawn in `docs/images/fit_scores_tests/fit_scores_with_reference_stops_where_the_ratio_rises.png`.
    #[test]
    fn test_fit_scores_with_reference_stops_where_the_ratio_rises() {
        const N_SEED: f64 = 400_000.0;
        const SEED_SCORE: i64 = 12;
        const TRUE_LAMBDA: f64 = 0.4;
        const K_RATIO: f64 = 1.5;
        const RAMP_START: i64 = 24;
        const RAMP_HEIGHT: f64 = 150.0;
        const RAMP_DECAY: f64 = 0.05;
        let at_least = |x: i64, scale: f64| {
            (scale * N_SEED * (-TRUE_LAMBDA * (x - SEED_SCORE) as f64).exp()).round() as i64
        };
        let (mut reference, mut real, mut plain) = (Vec::new(), Vec::new(), Vec::new());
        for s in SEED_SCORE..=44 {
            let per_bin =
                |scale: f64| (at_least(s, scale) - at_least(s + 1, scale)).max(0) as usize;
            reference.extend(std::iter::repeat_n(s as f64, per_bin(1.0)));
            plain.extend(std::iter::repeat_n(s as f64, per_bin(K_RATIO)));
            let ramp = if s >= RAMP_START {
                (RAMP_HEIGHT * (-RAMP_DECAY * (s - RAMP_START) as f64).exp()).round() as usize
            } else {
                0
            };
            real.extend(std::iter::repeat_n(s as f64, per_bin(K_RATIO) + ramp));
        }
        let ramped = fit_scores_with_reference(&real, &reference).unwrap();
        assert_eq!(
            (ramped.bend_score, ramped.score_lo, ramped.score_hi),
            (Some(26), 18, 25),
            "{ramped:?}"
        );
        assert!((ramped.lambda - 0.385).abs() < 0.005, "{}", ramped.lambda);
        assert!(
            (ramped.reference_lambda.unwrap() - TRUE_LAMBDA).abs() < 0.005,
            "{:?}",
            ramped.reference_lambda
        );
        assert_eq!(ramped.reference_survival[0], (SEED_SCORE, reference.len() as u64));

        // Without the ramp the fit runs to the count floor; the constant ratio is harmless.
        let unramped = fit_scores_with_reference(&plain, &reference).unwrap();
        assert_eq!(
            (unramped.bend_score, unramped.score_lo, unramped.score_hi),
            (None, 26, 33),
            "{unramped:?}"
        );
        assert!((unramped.lambda - TRUE_LAMBDA).abs() < 0.005, "{}", unramped.lambda);
        save_for_figure(
            "fit_scores_with_reference_stops_where_the_ratio_rises",
            vec![
                figure_case(
                    "1.5 x reference + related pairs from score 24",
                    &real,
                    &reference,
                    Some(TRUE_LAMBDA),
                    Some(&ramped),
                ),
                figure_case(
                    "1.5 x reference",
                    &plain,
                    &reference,
                    Some(TRUE_LAMBDA),
                    Some(&unramped),
                ),
            ],
        );
    }

    /// One matching k-mer of `polarity4` at k = 13 on E. coli (lambda 0.899) scores 11.69,
    /// inside bin 23, x = 11.5 to 12. A score on a bin's lower edge is in that bin, and no
    /// positive lambda leaves every bin in.
    #[test]
    fn test_one_kmer_bin_holds_the_score_of_one_kmer() {
        assert_eq!(one_kmer_bin(13, 0.899), 23);
        assert_eq!(one_kmer_bin(12, 0.5), 12);
        assert_eq!(one_kmer_bin(12, 0.0), 0);
    }

    /// Regions per bin of the 200 calibration proteins and of their shuffled copies,
    /// `polarity4` at k = 13 on E. coli, bins 8 (x = 4, the peak) to 41, from
    /// `docs/evalue_check/fit_curve_polarity4_ecoli.csv` in kmerseek PR 198. Drawn in
    /// `docs/images/evalue_fit_below_one_kmer_ecoli_polarity4.png` (k = 12, four draws).
    /// Without a lowest bin the fit reads bins 17 to 24, six of them below the bin of one
    /// k-mer. From `one_kmer_bin` it reads bins 28 to 35 and the slope doubles.
    #[test]
    fn test_fit_from_one_kmer_does_not_take_a_ratio_that_levels_off_for_relatives() {
        const REAL: [u64; 34] = [
            50662, 42332, 41486, 47116, 45677, 41996, 37438, 32488, 26459, 22091, 18565, 14724,
            12572, 10721, 9237, 7732, 6818, 5549, 4773, 3752, 3141, 2216, 1566, 1096, 698, 480,
            333, 229, 168, 107, 69, 41, 34, 24,
        ];
        const SHUFFLED: [u64; 34] = [
            25062, 21712, 21956, 25963, 26294, 26204, 23769, 21336, 19211, 16337, 14426, 12300,
            11074, 9897, 8619, 7678, 6545, 5426, 4619, 3566, 2942, 2074, 1497, 981, 654, 434, 277,
            199, 109, 86, 51, 31, 17, 16,
        ];
        let bins = |counts: &[u64]| -> ScoreBins {
            (8i64..)
                .zip(counts)
                .flat_map(|(b, &n)| std::iter::repeat_n(b as f64, n as usize))
                .collect()
        };
        let (real, shuffled) = (bins(&REAL), bins(&SHUFFLED));
        let read = |fit: &ScoreFit| {
            let r_database = (1000.0 * fit.lambda / BIN_WIDTH).round() / 1000.0;
            (fit.score_lo, fit.score_hi, fit.bend_score, r_database)
        };
        let every_bin = fit_bins_with_reference(&real, &shuffled, i64::MIN).unwrap();
        assert_eq!(read(&every_bin), (17, 24, Some(25), 0.337));
        let from_one_kmer =
            fit_bins_with_reference(&real, &shuffled, one_kmer_bin(13, 0.899)).unwrap();
        assert_eq!(read(&from_one_kmer), (28, 35, Some(36), 0.757));
        assert_eq!(from_one_kmer.survival, every_bin.survival);
        assert_eq!(from_one_kmer.reference_survival, every_bin.reference_survival);
    }

    /// A chance curve whose scores decay by e^-0.9 per bin from a peak at bin 5, with a
    /// spike at bin 0 (every region with no score) and, in the real curve
    /// only, homologs from bin 12 on. The fit reads the decay it was built with, 0.9, off
    /// the bins just after the real peak. Taking bin 0 as the peak instead puts bins 2 to
    /// 9 in the window -- the rising flank and the peak itself -- and returns 0.17, which
    /// is not the decay rate of anything.
    #[test]
    fn test_fit_ignores_the_zero_bin_when_it_is_the_tallest() {
        let (mut real, mut reference) = (Vec::new(), Vec::new());
        for b in 0..=20i64 {
            let chance = if b == DEGENERATE_BIN {
                5_000
            } else {
                (2_000.0 * (-0.9 * (b - 5).abs() as f64).exp()).round() as usize
            };
            let homologs = if b >= 12 {
                (900.0 * (-0.15 * (b - 12) as f64).exp()).round() as usize
            } else {
                0
            };
            reference.extend(std::iter::repeat_n(b as f64, chance));
            real.extend(std::iter::repeat_n(b as f64, chance + homologs));
        }
        let fit = fit_scores_with_reference(&real, &reference).unwrap();
        assert_eq!((fit.score_lo, fit.score_hi, fit.bend_score), (6, 9, None), "{fit:?}");
        assert!((fit.lambda - 0.9).abs() < 0.01, "{}", fit.lambda);

        // The spike alone is not a curve: nothing above it to fit, and no panic.
        assert_eq!(fit_scores(&vec![0.25; 5_000]), None);
    }

    /// The calibration counts each query's regions separately and in parallel, then adds
    /// the counts up. Counts made in parts and merged in any order must give the same bins,
    /// survival curve and fit as the scores kept in one list, which is what the fit read
    /// before it took `ScoreBins`. Fractional and non-finite scores are in the mix, since
    /// both are binned by a rule (floor, and left out) that the parts must follow too.
    #[test]
    fn test_score_bins_in_parts_match_one_list() {
        const N_SEED: f64 = 4000.0;
        const SEED_SCORE: i64 = 12;
        const TRUE_LAMBDA: f64 = 0.4;
        let at_least =
            |x: i64| (N_SEED * (-TRUE_LAMBDA * (x - SEED_SCORE) as f64).exp()).round() as i64;
        let mut scores = Vec::new();
        for s in SEED_SCORE..=30 {
            let exactly = (at_least(s) - at_least(s + 1)).max(0) as usize;
            // Spread each bin's regions over [s, s + 1) so flooring is exercised.
            scores.extend((0..exactly).map(|i| s as f64 + (i % 10) as f64 / 10.0));
        }
        scores.extend([f64::INFINITY, f64::NAN, f64::NEG_INFINITY]);
        let whole: ScoreBins = scores.iter().copied().collect();
        // Three uneven parts, merged in an order different from the one they were cut in.
        let (a, rest) = scores.split_at(scores.len() / 7);
        let (b, c) = rest.split_at(rest.len() / 2);
        let part = |xs: &[f64]| xs.iter().copied().collect::<ScoreBins>();
        let merged = part(c).merge(part(a)).merge(part(b));
        assert_eq!(merged, whole);
        assert_eq!(merged.n_regions(), scores.len() as u64 - 3);
        assert_eq!(merged.per_bin(), bin_counts(&scores));
        assert_eq!(merged.survival(), survival_counts(&scores));
        assert_eq!(fit_bins(&merged, i64::MIN), fit_scores(&scores));
        assert!(fit_bins(&merged, i64::MIN).is_some());
        assert_eq!(
            fit_bins_with_reference(&merged, &whole, i64::MIN),
            fit_scores_with_reference(&scores, &scores)
        );
        assert_eq!(ScoreBins::default().per_bin(), Vec::new());
    }

    /// Drawn in `docs/images/fit_scores_tests/survival_and_bin_counts.png`.
    #[test]
    fn test_bin_counts() {
        assert_eq!(
            bin_counts(&[12.0, 12.0, 13.0, 15.5, 15.0]),
            vec![(12, 2), (13, 1), (14, 0), (15, 2)]
        );
    }

    /// Two bins tie for the most regions: the tail starts after the last of them, which is
    /// what `usable_bins` in scripts/plot_fit_scores_tests.py assumes.
    #[test]
    fn test_tail_bins_start_after_the_last_of_tied_peaks() {
        assert_eq!(
            tail_bins(&[(12, 100), (13, 100), (14, 60), (15, 40)]),
            vec![(14, 60), (15, 40)]
        );
    }

    /// Drawn in `docs/images/fit_scores_tests/fit_scores_needs_enough_bins.png`.
    #[test]
    fn test_fit_scores_needs_enough_bins() {
        // Three bins with at least MIN_BIN_COUNT regions after the skipped seed bin: fewer
        // than MIN_FIT_POINTS.
        let mut scores = vec![12.0; 100];
        scores.extend(vec![13.0; 60]);
        scores.extend(vec![14.0; 40]);
        scores.extend(vec![15.0; MIN_BIN_COUNT as usize + 1]);
        assert_eq!(fit_scores(&scores), None);
        assert_eq!(fit_scores(&[]), None);
        save_for_figure(
            "fit_scores_needs_enough_bins",
            vec![figure_case("three usable bins", &scores, &[], None, None)],
        );
    }

    /// Counts that grow with the score describe no exponential tail; neither fit will read
    /// a lambda off them.
    ///
    /// Drawn in `docs/images/fit_scores_tests/fits_refuse_a_rising_curve.png`.
    #[test]
    fn test_fits_refuse_a_rising_curve() {
        let mut rising = vec![12.0; 100];
        for (score, n) in [(13.0, 30), (14.0, 40), (15.0, 50), (16.0, 60)] {
            rising.extend(std::iter::repeat_n(score, n));
        }
        assert_eq!(fit_scores(&rising), None);
        let mut flat = vec![12.0; 100];
        for score in [13.0, 14.0, 15.0, 16.0] {
            flat.extend(std::iter::repeat_n(score, 45));
        }
        assert_eq!(fit_scores_with_reference(&rising, &flat), None);
        // The same counts falling with the score fit fine. Least squares through ln(count)
        // at scores 13..=16 gives slope -(3 ln(60/30) + ln(50/40)) / 10 = -ln(10) / 10.
        let mut falling = vec![12.0; 100];
        for (score, n) in [(13.0, 60), (14.0, 50), (15.0, 40), (16.0, 30)] {
            falling.extend(std::iter::repeat_n(score, n));
        }
        let falling_fit = fit_scores(&falling).unwrap();
        assert!((falling_fit.lambda - 10f64.ln() / 10.0).abs() < 1e-12);
        save_for_figure(
            "fits_refuse_a_rising_curve",
            vec![
                figure_case("rising", &rising, &[], None, None),
                figure_case("rising against a flat reference", &rising, &flat, None, None),
                figure_case("falling", &falling, &[], None, Some(&falling_fit)),
            ],
        );
    }

    /// The window is stored in bins; `x_range` gives it back in nats. Bins 15..=22 of width
    /// 0.5 cover x from 7.5 up to but not including 11.5.
    #[test]
    fn test_calibration_reads_its_fit_window_in_x() {
        let fit = KaCalibration {
            score_lo: 15,
            score_hi: 22,
            bin_width: 0.5,
            r_database: 0.806,
            ..KaCalibration::placeholder(ExtensionScoring::default(), 0.0115)
        };
        assert_eq!(fit.n_fit_points(), 8);
        assert_eq!(fit.x_range(), (7.5, 11.5));
        assert_eq!(fit.ka_params(), KaParams { k: 0.0115, r_database: 0.806 });
    }

    fn stored(mismatch_penalty: f64, xdrop: f64) -> KaCalibration {
        KaCalibration::placeholder(ExtensionScoring { mismatch_penalty, xdrop }, 0.1)
    }

    #[test]
    fn test_scoring_from_stored_fits_prefers_the_default_penalty() {
        let fits = [stored(3.0, 8.0), stored(2.0, 8.0), stored(2.0, 12.0)];
        assert_eq!(
            scoring_from_stored_fits(&fits, None),
            Some(ExtensionScoring { mismatch_penalty: 2.0, xdrop: 8.0 })
        );
        assert_eq!(
            scoring_from_stored_fits(&fits, Some(12.0)),
            Some(ExtensionScoring { mismatch_penalty: 2.0, xdrop: 12.0 })
        );
    }

    #[test]
    fn test_scoring_from_stored_fits_falls_back_to_the_first_fit() {
        let fits = [stored(3.0, 8.0), stored(1.0, 8.0)];
        assert_eq!(
            scoring_from_stored_fits(&fits, None),
            Some(ExtensionScoring { mismatch_penalty: 3.0, xdrop: 8.0 })
        );
    }

    #[test]
    fn test_scoring_from_stored_fits_none_without_a_usable_fit() {
        assert_eq!(scoring_from_stored_fits(&[], None), None);
        assert_eq!(scoring_from_stored_fits(&[stored(2.0, 8.0)], Some(5.0)), None);
    }

    #[test]
    fn test_decoy_null_names_match_the_flag_values() {
        assert_eq!(DecoyNull::Database.to_string(), "database");
        assert_eq!(DecoyNull::Shuffled.to_string(), "shuffled");
        assert_eq!(DecoyNull::ShuffledDipeptide.to_string(), "shuffled-dipeptide");
        assert_eq!(DecoyNull::Reversed.to_string(), "reversed");
    }

    #[test]
    fn test_sampler_is_deterministic_and_distinct() {
        let a = SplitMix64::new(7).sample_indices(1000, 25);
        let b = SplitMix64::new(7).sample_indices(1000, 25);
        assert_eq!(a, b);
        assert_eq!(a.len(), 25);
        assert!(a.windows(2).all(|w| w[0] < w[1]));
        assert_eq!(SplitMix64::new(7).sample_indices(10, 25), (0..10).collect::<Vec<_>>());
    }

    fn dipeptide_counts(s: &str) -> std::collections::BTreeMap<(u8, u8), usize> {
        let mut counts = std::collections::BTreeMap::new();
        for w in s.as_bytes().windows(2) {
            *counts.entry((w[0], w[1])).or_insert(0) += 1;
        }
        counts
    }

    /// The one sequence in a FASTA file, header dropped and lines joined.
    fn read_single_fasta(path: &str) -> String {
        std::fs::read_to_string(path)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('>'))
            .collect::<Vec<_>>()
            .concat()
    }

    /// Human BCL2 (P10415, `TEST_BLC2_FASTA`). Same length, same first and last residue,
    /// every dipeptide as often as before, a different order, and the same order again from
    /// the same seed.
    #[test]
    fn test_dipeptide_shuffle_keeps_every_dipeptide_count() {
        let bcl2 = read_single_fasta(TEST_BLC2_FASTA);
        let bcl2 = bcl2.as_str();
        assert_eq!(bcl2.len(), 239, "BCL2_HUMAN is 239 residues");
        let shuffled = dipeptide_shuffle(bcl2, &mut SplitMix64::new(3));
        assert_eq!(shuffled.len(), bcl2.len());
        assert_eq!(dipeptide_counts(&shuffled), dipeptide_counts(bcl2));
        assert_eq!(shuffled.as_bytes()[0], b'M');
        assert_eq!(shuffled.as_bytes()[shuffled.len() - 1], b'K');
        assert_ne!(shuffled, bcl2);
        assert_eq!(shuffled, dipeptide_shuffle(bcl2, &mut SplitMix64::new(3)));
        assert_ne!(shuffled, dipeptide_shuffle(bcl2, &mut SplitMix64::new(4)));
        // A plain shuffle of the same sequence does not keep the dipeptides.
        assert_ne!(
            dipeptide_counts(&make_decoy(bcl2, DecoyNull::Shuffled, &mut SplitMix64::new(3))),
            dipeptide_counts(bcl2)
        );
        // Too short to rearrange, all one residue, or not ASCII: returned as is.
        assert_eq!(dipeptide_shuffle("MK", &mut SplitMix64::new(1)), "MK");
        assert_eq!(dipeptide_shuffle("AAAAAA", &mut SplitMix64::new(1)), "AAAAAA");
        assert_eq!(dipeptide_shuffle("MKTÅYIAK", &mut SplitMix64::new(1)), "MKTÅYIAK");
    }

    #[test]
    fn test_make_decoy() {
        let mut rng = SplitMix64::new(1);
        assert_eq!(make_decoy("MKTAYIAK", DecoyNull::Database, &mut rng), "MKTAYIAK");
        assert_eq!(make_decoy("MKTAYIAK", DecoyNull::Reversed, &mut rng), "KAIYATKM");
        assert_eq!(
            make_decoy("MKTAYIAK", DecoyNull::Shuffled, &mut SplitMix64::new(1)),
            "YATKIAMK"
        );
        // BCL2_HUMAN residues 1-20. The same 19 dipeptides in a different order, first and
        // last residue kept (MA AH HA AG GR RT TG GY YD DN NR RE EI IV VM MK KY YI IH).
        assert_eq!(
            make_decoy(
                "MAHAGRTGYDNREIVMKYIH",
                DecoyNull::ShuffledDipeptide,
                &mut SplitMix64::new(1)
            ),
            "MKYDNRTGREIVMAGYIHAH"
        );
        assert_eq!(DecoyNull::default(), DecoyNull::ShuffledDipeptide);
    }
}
