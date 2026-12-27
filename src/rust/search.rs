use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};
use std::fmt::{Display, Formatter};
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, OnceLock};

use anyhow::Result;
use dashmap::DashMap;
use indicatif::{ProgressBar, ProgressStyle};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use statrs::distribution::{DiscreteCDF, Poisson};
use statrs::function::factorial::ln_factorial;

use crate::aminoacid::encoded_residues_agree;
use crate::errors::{IndexError, IndexResult};
use crate::evalue::{
    calibration_defaults, database_places, fit_area, fit_bins, fit_bins_with_reference, make_decoy,
    query_places, run_evalue, run_evalue_midp, run_evalue_step, score_bin, search_area, AreaFit,
    DecoyNull, EllTable, EvalueSource, KaArea, KaCalibration, RegionBins, ScoreFit,
    ScoreLengthCalibration, SplitMix64, BIN_WIDTH, MIN_BIN_COUNT, MIN_FIT_POINTS,
};
use crate::hash_functions::residue_encoder;
use crate::index::{ProteomeIndex, SearchCache, StoredComposition};
use crate::kmer_protein_index::KmerProteinIndex;
use crate::profile::{Step, Timer};
use crate::seg;
use crate::significance;
use crate::sketch::ProteinSketch;
use crate::types::MolType;

/// Default progress interval for FASTA processing (log progress every N sequences)
pub const DEFAULT_PROGRESS_INTERVAL: u32 = 1000;

/// Default batch size for FASTA processing (process N sequences per batch)
pub const DEFAULT_BATCH_SIZE: usize = 1000;

/// Exponent of the target-length penalty in `SearchResult::coverage_score`: the score is
/// divided by `target_length^COVERAGE_LENGTH_EXPONENT`. Folddisco's default, 0.5.
pub const COVERAGE_LENGTH_EXPONENT: f64 = 0.5;

/// Result-level filters applied while a search is running, so that results failing the
/// filters are never allocated into the results `Vec` in the first place (as opposed to
/// building the full unfiltered `Vec` and then filtering it down afterward).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SearchFilters {
    /// Minimum containment score (query-side) required to keep a match.
    pub threshold: f64,
    /// Minimum number of shared k-mers required to keep a match.
    pub min_shared_kmers: usize,
    /// Keep a pair only if its lowest `region_evalue` is at or below this: the number of
    /// regions this strong expected by chance for this query against the whole database.
    /// `f64::INFINITY` keeps every pair, including one whose regions have no E-value;
    /// any finite cap drops such a pair.
    pub max_evalue: f64,
    /// A k-mer found in more targets than this is common: a pair needs at least one shared
    /// k-mer that is not. None, the default, treats every k-mer alike. Common k-mers still
    /// count towards `min_shared_kmers` and still make up regions; they only cannot be a
    /// pair's sole evidence.
    pub max_kmer_targets: Option<usize>,
    /// Keep a pair only if two unrelated proteins of the same sizes would share at least as
    /// many k-mers with probability at most this: the whole-protein Poisson tail must be at
    /// or below it. This is a hard floor, checked from protein ID list lengths
    /// before any target is read. In effect it is a minimum shared k-mer count that grows
    /// with the chance overlap of the two proteins. None, the default here, turns it off.
    pub max_shared_kmer_pvalue: Option<f64>,
}

impl Default for SearchFilters {
    /// Accepts every result `compare()` produces. `max_evalue` is `f64::INFINITY`, which
    /// also keeps a pair whose regions have no E-value.
    fn default() -> Self {
        Self {
            threshold: 0.0,
            min_shared_kmers: 0,
            max_evalue: f64::INFINITY,
            max_kmer_targets: None,
            max_shared_kmer_pvalue: None,
        }
    }
}

/// Score subtracted per encoded position where query and target disagree, unless
/// `--extend-mismatch-penalty` sets another. Every benchmark and every fitted constant in
/// `docs/evalue.md` uses 2.
pub const DEFAULT_MISMATCH_PENALTY: f64 = 2.0;

/// The give-up margin unless `--extend-xdrop` sets another. With a penalty of 2, four
/// disagreeing positions in a row cost 8 and end the extension.
pub const DEFAULT_XDROP: f64 = 8.0;

/// The two numbers that decide how a region grows past its seed and what its score is.
/// Together with the alphabet and seed length they fix the E-value's constants, so a
/// fit (`KaCalibration`) is keyed by them.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ExtensionScoring {
    /// Score subtracted per disagreeing encoded position; each agreeing position adds 1.
    /// Must be positive.
    pub mismatch_penalty: f64,
    /// The give-up margin (BLAST's X-drop): extension stops once the running score has
    /// fallen this far below its best so far.
    pub xdrop: f64,
}

impl ExtensionScoring {
    /// Checks the two values the way both `kmerseek index` and `kmerseek search` need: the
    /// penalty must be above 0 (at 0 no lambda exists and nothing can be fitted), and the
    /// give-up margin must be 0 or more (a negative one ends every extension at its first
    /// mismatch). NaN fails both.
    pub fn new(mismatch_penalty: f64, xdrop: f64) -> Result<Self, String> {
        if !(mismatch_penalty.is_finite() && mismatch_penalty > 0.0) {
            return Err(format!(
                "--extend-mismatch-penalty must be above 0 (got {mismatch_penalty}); at 0 an \
                 agreeing run has no Karlin-Altschul lambda"
            ));
        }
        if xdrop.is_nan() || xdrop < 0.0 {
            return Err(format!(
                "--extend-xdrop must be 0 or more (got {xdrop}); a negative give-up margin \
                 would end every extension at its first mismatch"
            ));
        }
        Ok(Self { mismatch_penalty, xdrop })
    }
}

impl Default for ExtensionScoring {
    fn default() -> Self {
        Self { mismatch_penalty: DEFAULT_MISMATCH_PENALTY, xdrop: DEFAULT_XDROP }
    }
}

/// How far past its exact seed a matched region may grow, at what cost per mismatch, and
/// how the grown region is scored.
///
/// A region from `find_matched_regions` is a maximal exact run in the encoded alphabet: one
/// class flip ends it. Between remote homologs the HP pattern is conserved per column far
/// better than any 23-residue stretch of it is conserved exactly (2024-kmerseek-analysis
/// notebooks 230 and 232), so an exact run is a seed, not the match. `extend_regions` walks
/// outward from each seed along the stored encoded sequences, +1 per agreeing position and
/// `-mismatch_penalty` per disagreeing one, and stops when the running score has fallen
/// `xdrop` below its best. Two seeds on one diagonal whose extensions meet become one
/// region.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExtensionParams {
    /// Mismatch penalty and give-up margin.
    pub scoring: ExtensionScoring,
    /// K and r_database for the E-value: from the fit stored in the index for this
    /// `scoring`, a fit run before the search, or `--ka-k` (`ProteinSearcher::resolve_ka`).
    /// None when there is no fit: regions are still extended, `region_ka_bits` and
    /// `region_ka_evalue` stay empty, no region is chained, and `region_evalue` is
    /// `region_run_evalue` times the step factor (`evalue::run_step_factor`), which needs
    /// no K.
    pub ka: Option<KaParams>,
    /// Chain colinear regions at most this many residues apart (on the query) into one
    /// region scored with Karlin-Altschul sum statistics. 0 leaves every region on its own.
    /// See `chain_regions`.
    pub chain_max_gap: u32,
    /// How far in diagonal any chained region may sit from the chain's first region, i.e.
    /// the largest net indel a chain tolerates. 0 chains only on one diagonal.
    pub chain_max_shift: u32,
}

/// The two constants of the E-value a search runs with: E = K m n e^(-lambda
/// r_database S), lambda the closed form at the region's `pr_same`. With a
/// `KaArea::ScoreLength` fit the places a region could start stand in for m n.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KaParams {
    /// Karlin-Altschul K, the fraction of the counted places that start a region. It
    /// depends on the alphabet, the seed length, the penalty, the give-up margin and the
    /// database, so it is fitted on the index in use.
    pub k: f64,
    /// Factor on every pair's closed-form lambda; 1 keeps the closed form.
    pub r_database: f64,
}

impl KaParams {
    /// Bit score of raw score `score` at this pair's `lambda`: (lambda S - ln K) / ln 2,
    /// floored at 0.
    pub fn bits(&self, lambda: f64, score: f64) -> f64 {
        ((lambda * score - self.k.ln()) / std::f64::consts::LN_2).max(0.0)
    }

    /// E-value of raw score `score` at this pair's `lambda`, for a query of `m` residues
    /// against a database of `n`: K m n e^(-lambda S).
    pub fn evalue(&self, lambda: f64, score: f64, m: f64, n: f64) -> f64 {
        self.k * m * n * (-lambda * score).exp()
    }

    /// E-value of raw score `score` at this pair's `lambda` when a region could start in
    /// `places` places (`evalue::search_area`): K places e^(-lambda S).
    pub fn evalue_in_places(&self, lambda: f64, score: f64, places: f64) -> f64 {
        self.k * places * (-lambda * score).exp()
    }
}

/// Targets whose class sequences (`class_sequence`) give the database's match probability
/// during a fit.
const COMPOSITION_SAMPLE: usize = 200;

/// What `ProteinSearcher::calibrate_ka` found.
#[derive(Debug, Clone, PartialEq)]
pub struct KaCalibrationReport {
    /// The fit, or None when the calibration queries gave too few regions to fit on.
    pub fitted: Option<KaCalibration>,
    /// Chance that two positions drawn from the sampled database sequences share a class:
    /// the `match_prob` (`u` in the explainer) of the database against itself.
    pub match_probability: f64,
    /// Calibration queries searched.
    pub n_queries: usize,
    /// Regions those queries produced, at any score.
    pub n_regions: usize,
    /// Reference queries searched and the regions they produced: `n_queries` x
    /// `reference_shuffles` shuffles of the same sequences, and the chance curve the fit
    /// is read against. Zero under a null that has no reference.
    pub n_reference_queries: usize,
    pub n_reference_regions: usize,
    /// What a `KaArea::ScoreLength` fit counted places with. None when `fitted` counts
    /// `KaArea::Residues`: asked for, or because no `score-length` fit could be made.
    pub score_length: Option<ScoreLengthCalibration>,
}

/// What a calibration run is asked for; see `ProteinSearcher::calibrate_ka`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KaCalibrationSettings {
    /// Mismatch penalty and give-up margin to fit for.
    pub scoring: ExtensionScoring,
    /// What the calibration queries are.
    pub null: DecoyNull,
    /// For `DecoyNull::Database`: what the reference queries, which decide where the fit
    /// stops, are.
    pub reference: DecoyNull,
    /// For `DecoyNull::Database`: how many times each reference query is shuffled. The
    /// reference only has to hold `MIN_BIN_COUNT` regions per score bin for that bin to
    /// be usable, and above about 40 bits per seed (k x log2 classes) a chance k-mer
    /// match is rare enough that one shuffle per query does not reach it however many
    /// queries are searched: in the 0.4 dark-set store 21 of 140 indexes refused their
    /// fit with 6 to 2_655 chance regions in total, protein20 at k >= 9 and uniprot18 at
    /// k >= 10 among them, against a median 1.7M for the indexes that fitted. Shuffling
    /// each query n times multiplies the chance curve by n and leaves the real curve
    /// alone; the fit reads a ratio whose baseline is a fitted line, so the constant
    /// ln n it adds is absorbed by that line's intercept. 1 is the old behaviour.
    pub reference_shuffles: usize,
    /// How many database sequences to search.
    pub n_queries: usize,
    /// Seed of the sampler that picks them.
    pub seed: u64,
    /// How the fit counts the places where a chance region could start.
    pub area: KaArea,
}

/// Where the r_database and K in use came from; see `ProteinSearcher::resolve_ka`.
#[derive(Debug, Clone, PartialEq)]
pub enum KaSource {
    /// Given on the command line (`--ka-k`), with the closed-form lambda per pair
    /// (r_database 1).
    Given,
    /// Given on the command line as a whole fit (`--ka-k` and `--ka-r-database`), such as
    /// one stored in another index.
    GivenFit,
    /// A fit stored in the index when it was built.
    Index(Box<KaCalibration>),
    /// A fit run just now, before the search.
    Fitted(Box<KaCalibration>),
    /// No fit exists and none could be made; the reason says why.
    Unfitted(String),
}

impl Display for KaSource {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        match self {
            KaSource::Given => write!(f, "--ka-k, closed-form lambda"),
            KaSource::GivenFit => write!(f, "--ka-k and --ka-r-database"),
            KaSource::Index(fit) => write!(f, "stored in the index: {fit}"),
            KaSource::Fitted(fit) => write!(f, "fitted now: {fit}"),
            KaSource::Unfitted(reason) => write!(
                f,
                "no fit ({reason}); regions are extended but not chained, region_ka_bits \
                 and region_ka_evalue are left empty, and region_evalue is the run E-value \
                 times (1 - Pr(same)) / ln(1 / Pr(same))"
            ),
        }
    }
}

/// Chance that `n_segments` chained regions between an unrelated pair add up to at least
/// `sum_normalised_score` (Karlin & Altschul 1993, PNAS 90:5873, equation 5 with the sum
/// statistic's tail):
///
/// P(T_r >= t) ~ e^-t t^(r-1) / (r! (r-1)!), with r the number of regions and t the sum.
///
/// Each region's normalised score is lambda S_i - ln(K m n): its raw score in nats (the
/// natural-log unit of chance), less the size of the search. The approximation needs each
/// of them positive and the sum well above 0; a non-positive sum returns 1.
pub fn karlin_altschul_sum_p(sum_normalised_score: f64, n_segments: u32) -> f64 {
    karlin_altschul_sum_ln_p(sum_normalised_score, n_segments).exp()
}

/// ln of `karlin_altschul_sum_p`, at most 0. The log form is what `chain_regions` keeps:
/// a long chain's P underflows to 0 in `f64`, and its bits are read off ln P directly.
pub fn karlin_altschul_sum_ln_p(sum_normalised_score: f64, n_segments: u32) -> f64 {
    let (t, r) = (sum_normalised_score, n_segments);
    if t <= 0.0 || r == 0 {
        return 0.0;
    }
    let ln_fact = |x: u32| ln_factorial(u64::from(x));
    (-t + (f64::from(r) - 1.0) * t.ln() - ln_fact(r) - ln_fact(r - 1)).min(0.0)
}

/// Fraction of an encoded sequence in each class, indexed by the class's byte. Gaps and
/// unknowns count too, since a match against them is also a match in the run. An array,
/// not a map: `compare` needs the target's composition once per candidate pair, and 256
/// floats on the stack cost nothing to build or drop.
pub type ClassComposition = [f64; 256];

fn class_composition(encoded: &[u8]) -> ClassComposition {
    let mut counts = [0.0f64; 256];
    for &b in encoded {
        counts[b as usize] += 1.0;
    }
    let n = encoded.len().max(1) as f64;
    for c in counts.iter_mut() {
        *c /= n;
    }
    counts
}

/// A `ClassComposition` from the shares an index stores, by class byte; missing ones are 0.
fn composition_from_shares(shares: &[f64]) -> ClassComposition {
    std::array::from_fn(|c| shares.get(c).copied().unwrap_or(0.0))
}

/// Probability that two positions drawn from these compositions fall in the same class.
fn match_probability(p: &ClassComposition, q: &ClassComposition) -> f64 {
    p.iter().zip(q).map(|(a, b)| a * b).sum()
}

/// The sequence a match is counted on: the encoded sequence, or the raw residues for
/// `protein`, which stores no encoded one. None when the sketch stores no sequence, and for
/// any other alphabet when the encoded one is missing: counting a reduced alphabet's matches
/// on amino-acid letters would give a pr_same near 0 and wrong runs, with no error.
pub(crate) fn class_sequence(sketch: &ProteinSketch) -> Option<&[u8]> {
    let encoded = sketch.get_moltype_sequence();
    // `MolType::new` stores sourmash's `protein` as `protein20`.
    let sequence = if sketch.moltype().get() == "protein20" {
        encoded.or_else(|| sketch.get_raw_sequence())
    } else {
        encoded
    };
    sequence.map(str::as_bytes)
}

/// The length of `class_sequence`, m in the E-values; 0 when there is none.
fn class_length(sketch: &ProteinSketch) -> f64 {
    class_sequence(sketch).map_or(0, <[u8]>::len) as f64
}

/// Where `MatchedRegion::pr_same` is counted from: the query-target pair's two whole
/// proteins (`Pair`), or each region's own positions (the region rules, see
/// `region_pr_same`). The default is `RegionLengthScaled`.
///
/// An index records the one rule its fits were made with (`ProteomeIndex::pr_same_rule`),
/// stored as the variant's position: add a variant only at the end, and move
/// `index::SCHEMA_VERSION` with any other change to this list. A version that meets a
/// position past its last variant, written by a later version, loads the index and reads
/// it as a rule it does not know: the index's fits are not used, and a search counts
/// Pr(same) by `--pr-same-from`, or the default without it. The search CSV writes
/// the variant as `--pr-same-from` takes it (kebab-case); bincode writes only the position.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, clap::ValueEnum, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum PrSameScope {
    /// The positions inside each region (`region_pr_same`). A run that stays in one class
    /// raises its own Pr(same), so a long run inside a low-complexity stretch does not get a
    /// falsely small E-value.
    Region,
    /// The positions inside each region, scaled by how much the two proteins' compositions
    /// overlap (`region_pr_same_scaled`), so a region whose classes come in the shares the
    /// proteins predict gets the whole proteins' value exactly.
    RegionScaled,
    /// The positions inside each region, with the database's class composition in place
    /// of the two proteins' (`database_classes`): a region whose classes come in the shares
    /// the database predicts gets the database's Pr(same), the same for every pair. Needs
    /// an index that stores the composition (`ensure_database_composition`).
    RegionDatabase,
    /// The two whole proteins of the query-target pair (`match_probability`): one value
    /// for every region of a pair. Also accepted as `protein` on the command line. Its fits
    /// are stored under `ka_calibration_pair` (`index::ka_calibration_key`).
    #[value(alias = "protein")]
    Pair,
    /// region-scaled, with the overlap of the two proteins' class compositions (how alike
    /// the shares of each class are in the query and the target; 1 when they are the same)
    /// applied only as far as the count rests on the two whole proteins, not on the
    /// region's own agreeing positions (`region_pr_same_length_scaled`). Its effect fades
    /// as the agreeing positions grow; their number counts, not the region's span. A short
    /// region in an alphabet of many classes gets nearly region-scaled's value; a long
    /// region in an alphabet of few classes, the case of low-complexity matches, nearly
    /// region's. Positions are paired along the region's first diagonal, so in a chain
    /// whose members shift diagonal the later members' positions are paired off by the
    /// shift: the agreeing positions are undercounted and the overlap applied too fully.
    /// The default.
    #[default]
    RegionLengthScaled,
}

/// The value as `--pr-same-from` takes it, e.g. `region-database`.
impl Display for PrSameScope {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        use clap::ValueEnum;
        let value = self.to_possible_value().expect("no PrSameScope variant is skipped");
        f.write_str(value.get_name())
    }
}

/// An index's stored rule for messages: its `--pr-same-from` value, or a note that a later
/// kmerseek wrote one this version does not know (`ProteomeIndex::pr_same_rule`).
pub fn describe_index_rule(rule: Option<PrSameScope>) -> String {
    match rule {
        Some(rule) => rule.to_string(),
        None => "a rule a later kmerseek wrote, which this version does not know".to_string(),
    }
}

/// Pseudo-counts per class that `region_pr_same` adds to a region's counts, spread over the
/// classes by the whole proteins' compositions. They matter for alphabets with more classes,
/// where a short region does not show every class. Between random 6-class sequences, runs
/// of 4 or more at E <= 0.01, 0.1 and 1 came out at 0.22-0.23 of the expected count with 2
/// per class and 0.02-0.12 with none (0.36-0.65 with whole-protein compositions). Between
/// random 2-class sequences they change little: 0.43-0.55 with 2 per class, 0.43-0.57 with
/// none, 0.59-0.78 with whole-protein compositions. From `scripts/region_pr_same_null.py`.
pub const PR_SAME_PSEUDOCOUNTS_PER_CLASS: f64 = 2.0;

/// One pair's whole-protein class statistics: `match_probability` of the two compositions,
/// and the share of agreeing positions each class would take if the two proteins were
/// random sequences with those compositions, p_c q_c / sum p q. Counted once per pair:
/// one pass over the target's sequence, next to `find_matched_regions`' walk over both.
pub struct PairClasses {
    /// Chance that a query position and a target position share a class.
    pub pr_same: f64,
    /// Expected class shares of an agreeing position.
    pub agree_shares: ClassComposition,
    /// Classes the pseudo-counts of `region_pr_same` are spread over: those present in
    /// both proteins (`pair_classes`), or every class of the alphabet for the database's
    /// statistics (`database_classes`).
    pub n_classes: usize,
    /// How much the two compositions overlap: (sum over classes c of sqrt(p_c q_c))^2, the
    /// squared Bhattacharyya coefficient. 1 when the compositions are the same, less
    /// otherwise.
    pub overlap: f64,
}

/// `PairClasses` of a query and one target. None when either sequence is not stored, or
/// the two share no class.
fn pair_classes(query: &PreparedQuery<'_>, target: &ProteinSketch) -> Option<PairClasses> {
    let q_composition = query.composition.as_ref()?;
    let t_composition = class_composition(class_sequence(target)?);
    let pr_same = match_probability(q_composition, &t_composition);
    if pr_same <= 0.0 {
        return None;
    }
    let mut agree_shares = [0.0; 256];
    let mut n_classes = 0;
    for (c, share) in agree_shares.iter_mut().enumerate() {
        *share = q_composition[c] * t_composition[c] / pr_same;
        n_classes += usize::from(*share > 0.0);
    }
    let root_overlap: f64 =
        q_composition.iter().zip(&t_composition).map(|(&p, &q)| (p * q).sqrt()).sum();
    Some(PairClasses { pr_same, agree_shares, n_classes, overlap: root_overlap * root_overlap })
}

/// The class statistics `region_pr_same` needs, from one composition `d` standing for both
/// sides of every pair: Pr(same) = sum d_c^2, agreeing shares d_c^2 / sum d^2, overlap 1.
/// With them `region_pr_same` of a region with no agreeing position counted is sum d_c^2
/// exactly, since its same-composition assumption holds. None when the composition is empty.
///
/// The pseudo-counts are 2 per class of the alphabet (`Alphabet::size`: 2 for an HP
/// alphabet, 20 for protein20), not per letter seen in the database: one `X` among the
/// targets would otherwise take an HP alphabet's weight from 4 to 6 for every pair.
fn database_classes(composition: &ClassComposition, moltype: &str) -> Option<PairClasses> {
    let pr_same = match_probability(composition, composition);
    if pr_same <= 0.0 {
        return None;
    }
    let agree_shares: ClassComposition = std::array::from_fn(|c| composition[c].powi(2) / pr_same);
    let n_classes =
        crate::alphabets::Alphabet::from_moltype(crate::alphabets::canonical_moltype(moltype))
            .map_or_else(
                || composition.iter().filter(|&&share| share > 0.0).count(),
                |alphabet| alphabet.size(),
            );
    Some(PairClasses { pr_same, agree_shares, n_classes, overlap: 1.0 })
}

/// `database_classes` of the composition the index stores, or None when it stores none it
/// can use.
fn stored_database_classes(index: &ProteomeIndex) -> Option<PairClasses> {
    match index.class_composition() {
        StoredComposition::Shares(shares) => {
            database_classes(&composition_from_shares(&shares), index.moltype())
        }
        StoredComposition::Missing | StoredComposition::Empty => None,
    }
}

/// Chance that a query and a target position share a class, inside `region`:
///
/// ```text
/// pr_same = 1 / (sum over classes c of sqrt(f_c))^2
///
/// f_c = (a_c + alpha s_c) / (A + alpha)
/// a_c    agreeing positions of the region in class c (both residues the same letter),
///        on its diagonal from (start, target_start); A their sum
/// s_c    the share of agreeing positions in class c that the whole proteins predict, or
///        under `PrSameScope::RegionDatabase` the database (`PairClasses::agree_shares`)
/// alpha  PR_SAME_PSEUDOCOUNTS_PER_CLASS x `PairClasses::n_classes`: the classes present
///        in both proteins, or under `RegionDatabase` the classes of the alphabet
/// ```
///
/// Why not the whole proteins. A region between two low-complexity stretches has nearly
/// every position in one class on both sides, so inside it Pr(same) is close to 1, while
/// the whole proteins can give 0.5. Notebook 344 found the run and Karlin-Altschul E-values
/// 10 to 113 times too small this way, in proteins of 300 residues or more that SEG marks
/// as at least 15% low-complexity.
///
/// Why not the region's composition, sum_c p_c q_c over its two sides. A region is found
/// because its positions agree, so its own residues are biased toward whatever class pairs
/// agree most, and between random two-class sequences that rule gave 0.19-0.25 of the
/// expected chance runs, 4 to 5 times too few. If the query and target are locally random
/// with the same composition p, an agreeing position is in class c with chance
/// p_c^2 / sum p^2, so the observed shares f_c give p_c = sqrt(f_c) / sum sqrt(f), and
/// sum p_c^2 is the formula above. Between random two-class sequences it gave 0.43-0.55 of
/// the expected chance runs, against 0.59-0.78 from the whole proteins
/// (`PR_SAME_PSEUDOCOUNTS_PER_CLASS`).
///
/// For a pure run of one class it is 1, so the run is no evidence at all; for a run whose
/// classes come in the shares the proteins predict it is close to the whole-protein value.
/// Positions are paired along the region's first diagonal, so in a chain whose members
/// shift diagonal the later members' positions are paired off by the shift. None when the
/// region lies outside either stored sequence.
fn region_pr_same(q: &[u8], t: &[u8], region: &MatchedRegion, pair: &PairClasses) -> Option<f64> {
    region_pr_same_and_protein_share(q, t, region, pair).map(|(pr_same, _)| pr_same)
}

/// `region_pr_same`, and the share of its counts that come from the two whole proteins and
/// not from the region: alpha / (A + alpha) in `region_pr_same`'s letters. 1 for a region
/// with no agreeing position, and toward 0 as the region grows.
fn region_pr_same_and_protein_share(
    q: &[u8],
    t: &[u8],
    region: &MatchedRegion,
    pair: &PairClasses,
) -> Option<(f64, f64)> {
    let q_span = q.get(region.start as usize..region.end as usize)?;
    let t_span = t.get(region.target_start as usize..)?;
    let mut counts = [0u32; 256];
    let mut n_agree = 0u32;
    for (&a, &b) in q_span.iter().zip(t_span) {
        if a == b {
            counts[a as usize] += 1;
            n_agree += 1;
        }
    }
    let alpha = PR_SAME_PSEUDOCOUNTS_PER_CLASS * pair.n_classes as f64;
    let total = n_agree as f64 + alpha;
    if total <= 0.0 {
        return None;
    }
    let root_sum: f64 = counts
        .iter()
        .zip(&pair.agree_shares)
        .map(|(&a, &s)| ((a as f64 + alpha * s) / total).sqrt())
        .sum();
    Some(((1.0 / (root_sum * root_sum)).min(1.0), alpha / total))
}

/// `region_pr_same` times `PairClasses::overlap`:
///
/// ```text
/// pr_same = (sum over classes c of sqrt(p_c q_c))^2 / (sum over classes c of sqrt(f_c))^2
/// ```
///
/// `region_pr_same` supposes the query and the target have the same composition. Two
/// proteins never do, so with no agreeing position counted at all (f_c = s_c) it returns
/// the whole proteins' Pr(same) divided by the overlap, which is above the whole proteins'
/// value: between SCOPe40 domains under protein20, 0.070 on runs of 7 positions where the
/// whole proteins give 0.062, and a run E-value 2.3 times too large (2024-kmerseek-analysis
/// PR 234). Multiplying by the overlap removes that: f_c = s_c gives the whole proteins'
/// value exactly, and a region of one class gives its `region_pr_same` value times the
/// overlap, so less than under `region_pr_same`.
fn region_pr_same_scaled(
    q: &[u8],
    t: &[u8],
    region: &MatchedRegion,
    pair: &PairClasses,
) -> Option<f64> {
    region_pr_same(q, t, region, pair).map(|p| (p * pair.overlap).min(1.0))
}

/// `region_pr_same` times `PairClasses::overlap` raised to the share of the counts that
/// come from the two whole proteins:
///
/// ```text
/// pr_same = region_pr_same x overlap^w        w = alpha / (A + alpha)
/// ```
///
/// with A the region's agreeing positions and alpha the pseudo-counts, as in
/// `region_pr_same`. `region_pr_same_scaled` multiplies by the whole overlap however long
/// the region is. That is right for the part of the count that is the whole proteins'
/// prediction (it is what makes f_c = s_c give the whole proteins' value) and wrong for the
/// part the region itself shows: a region of 60 agreeing positions, 58 polar and 2
/// hydrophobic, between a protein that is 15% hydrophobic and one that is 53% has the same
/// composition on both sides, whatever the whole proteins have. For that region w is 4 / 64
/// and the overlap of 0.832 becomes 0.989. How fast the overlap fades depends on the
/// alphabet. alpha is 2 per letter present in both proteins (`pair_classes` counts every
/// letter, so X, B, Z or U add to it): 4 under hp_lehninger2 when both proteins hold both
/// classes, and under protein20 40 when both hold all 20 amino acids and no other letter.
/// Then 60 agreeing positions keep w = 4 / 64 under hp_lehninger2 but 40 / 100 under
/// protein20, and a run of 7 under protein20 keeps w = 40 / 47, nearly the whole overlap.
/// With no agreeing position w is 1 and the value is the whole proteins', as for
/// `region_pr_same_scaled`. The exponent is a choice, not derived.
///
/// The per-position value fades toward `region_pr_same` as A grows, but the run E-value's
/// Pr(same)^L does not lose the overlap: for a run of L positions whose agreeing positions
/// are the region's (A = L) the factor is overlap^(alpha L / (L + alpha)), which levels off
/// at overlap^alpha instead of falling as overlap^L does under `region_pr_same_scaled`.
///
/// Positions are paired along the region's first diagonal, so in a chain whose members
/// shift diagonal the later members' positions are paired off by the shift: A is
/// undercounted and w too large.
fn region_pr_same_length_scaled(
    q: &[u8],
    t: &[u8],
    region: &MatchedRegion,
    pair: &PairClasses,
) -> Option<f64> {
    region_pr_same_and_protein_share(q, t, region, pair)
        .map(|(pr_same, protein_share)| (pr_same * pair.overlap.powf(protein_share)).min(1.0))
}

/// Set once the first out-of-range region has been reported (see `measure_runs`).
static WARNED_REGION_OUTSIDE_SEQUENCE: AtomicBool = AtomicBool::new(false);

/// Set `run_length` on every region, before any chaining, while each region still sits on
/// one diagonal. A region whose span does not fit inside both stored sequences keeps
/// `run_length` 0, which leaves it without a run E-value, and is reported once on stderr.
fn measure_runs(regions: &mut [MatchedRegion], query: &ProteinSketch, target: &ProteinSketch) {
    let (Some(q), Some(t)) = (class_sequence(query), class_sequence(target)) else {
        return;
    };
    let agree = residues_agree(&query.moltype().to_string());
    for region in regions.iter_mut() {
        match longest_agreeing_run(q, t, region, &agree) {
            Some(run) => region.run_length = run,
            None => {
                // One warning per process: truncated stored sequences would otherwise print
                // a line per region per pair and bury the progress and `Total matches` lines.
                if !WARNED_REGION_OUTSIDE_SEQUENCE.swap(true, Ordering::Relaxed) {
                    eprintln!(
                        "Warning: region {}..{} on target {}..{} of {} vs {} lies outside the \
                         stored sequences ({} and {} long); it gets no run E-value. Further \
                         regions like it are not reported",
                        region.start,
                        region.end,
                        region.target_start,
                        region.target_end,
                        query.signature().name,
                        target.signature().name,
                        q.len(),
                        t.len()
                    );
                }
            }
        }
    }
}

/// Longest stretch of agreeing positions inside `region`'s span, walking its diagonal from
/// (`start`, `target_start`). None when the span runs past the end of either sequence.
fn longest_agreeing_run(
    q: &[u8],
    t: &[u8],
    region: &MatchedRegion,
    agree: &impl Fn(u8, u8) -> bool,
) -> Option<u32> {
    let q_span = q.get(region.start as usize..region.end as usize)?;
    let t_end = region.target_start as usize + q_span.len();
    let t_span = t.get(region.target_start as usize..t_end)?;
    let (mut best, mut current) = (0, 0);
    for (&a, &b) in q_span.iter().zip(t_span) {
        current = if agree(a, b) { current + 1 } else { 0 };
        best = best.max(current);
    }
    Some(best)
}

/// The Karlin-Altschul lambda for +1 / -penalty scoring when a random pair of positions
/// falls in the same class with probability `match_prob`: the positive root of
/// match_prob e^x + (1 - match_prob) e^(-penalty x) = 1. The explainer
/// (<https://seanome.github.io/kmerseek/karlin_altschul_explainer.html>) calls `match_prob`
/// `u`.
///
/// A positive root exists only when the expected score match_prob - penalty (1 - match_prob)
/// is negative, i.e. match_prob < penalty / (1 + penalty). Above that, agreement is what
/// these two compositions do by default and no run of it is surprising: returns 0.
///
/// The root is found by bisection between 0 and an upper bound. The left side is convex,
/// equals 1 at x = 0 and falls from there, so it crosses 1 exactly once above 0. The upper
/// bound starts at 1 and doubles until the left side is above 1 there, which puts the root
/// between 0 and it; e^x overflows by x = 1024, so that takes at most ten doublings.
pub fn karlin_altschul_lambda(match_prob: f64, penalty: f64) -> f64 {
    let mismatch_prob = 1.0 - match_prob;
    if match_prob <= 0.0 || match_prob.is_nan() || match_prob - penalty * mismatch_prob >= 0.0 {
        return 0.0;
    }
    let f = |x: f64| match_prob * x.exp() + mismatch_prob * (-penalty * x).exp();
    let mut upper = 1.0;
    while f(upper) <= 1.0 {
        upper *= 2.0;
    }
    let mut lower = 0.0;
    for _ in 0..80 {
        let mid = 0.5 * (lower + upper);
        if f(mid) > 1.0 {
            upper = mid;
        } else {
            lower = mid;
        }
    }
    let root = 0.5 * (lower + upper);
    // At the boundary match_prob = penalty / (1 + penalty) the root is 0 up to rounding; a
    // lambda of 1e-8 would make every E-value ~ K m n, which is the same "no evidence" answer.
    if root < 1e-6 {
        0.0
    } else {
        root
    }
}

impl SearchFilters {
    /// Whether a pair whose lowest region E-value is `best_evalue` is kept. None means no
    /// region of the pair has an E-value; only the uncapped default keeps it.
    fn evalue_passes(&self, best_evalue: Option<f64>) -> bool {
        self.max_evalue == f64::INFINITY || best_evalue.is_some_and(|e| e <= self.max_evalue)
    }
}

/// CSV-friendly version of SearchResult with matched region information
/// WHY: Each matched region gets its own row in the CSV, with all SearchResult similarity
/// metrics repeated for each region. This makes it easy to analyze individual matched regions
/// while still having access to the overall similarity metrics. Every CSV row must have matched
/// region data - SearchResults without matched regions are not included in the CSV output.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SearchResultCsv {
    // SearchResult fields
    pub query_name: String,
    pub query_md5: String,
    pub target_name: String,
    pub target_md5: String,
    pub containment: f64,
    pub n_intersecting_hashes: usize,
    pub ksize: u32,
    pub scaled: u32,
    pub moltype: String,
    /// Whether low-complexity (homopolymer) k-mers were removed from both the
    /// index and the query sketches for this search. Recorded per row, like
    /// ksize/scaled/moltype, so a results file is self-describing.
    pub remove_low_complexity: bool,
    pub jaccard: f64,
    pub max_containment: f64,
    pub average_abund: f64,
    pub median_abund: f64,
    pub std_abund: f64,
    pub containment_target_in_query: f64,
    pub f_weighted_target_in_query: f64,
    pub query_tfidf: f64,
    pub coverage_score: f64,
    pub mean_matched_kmer_freq: f64,
    pub sum_matched_kmer_freq: f64,
    pub query_expected_shared_kmers: f64,
    pub query_enrichment: f64,
    /// Joint k-mer frequency: Σ freq_query[h] * freq_target[h] for h in intersection.
    /// Dot product of query and target frequency vectors over shared k-mers.
    /// 0.0 when query frequencies are not available (one-pass mode).
    pub joint_kmer_freq: f64,
    // How many other things this result was tested alongside: candidate region placements,
    // targets, k-mers, and queries. Reported as separate numbers rather than multiplied into
    // a p-value, so no reported statistic changes depending on batch composition. See
    // SearchResult for what each one counts and how to combine them.
    pub region_search_space: usize,
    pub db_n_targets: usize,
    pub db_n_kmers: usize,
    pub run_n_queries: usize,
    /// The `--pr-same-from` rule this search counted `region_pr_same` by (see
    /// SearchResult::pr_same_from), e.g. `region-scaled`. The same on every row of a run.
    pub pr_same_from: PrSameScope,
    // MatchedRegion fields (always present - every CSV row has a matched region)
    pub region_start: u32,
    pub region_end: u32,
    pub region_subseq: String,
    pub target_start: u32,
    pub target_end: u32,
    pub target_subseq: String,
    pub moltype_seq: String,
    pub region_length: u32,
    pub region_n_shared_kmers: u32,
    pub region_expected_shared_kmers: f64,
    pub region_enrichment: f64,
    /// Sum of IDF over the k-mers inside this region (see MatchedRegion::tfidf).
    pub region_tfidf: f64,
    /// region_tfidf divided by region_n_shared_kmers (see MatchedRegion::mean_idf).
    pub region_mean_idf: f64,
    /// Encoded positions inside the region where query and target disagree. Zero unless the
    /// search ran with `--extend-mismatch-penalty`.
    pub region_n_mismatches: u32,
    /// Karlin-Altschul bit score of the region (see MatchedRegion::ka_bits). 0 without
    /// `--extend-mismatch-penalty`.
    pub region_ka_bits: f64,
    /// Karlin-Altschul E-value of an extended region (see MatchedRegion::ka_evalue). Empty
    /// when the region was not extended, its own region_pr_same gives no positive lambda, or
    /// the search has no K (no stored fit for its --pr-same-from, no fit made at search time,
    /// no --ka-k).
    pub region_ka_evalue: Option<f64>,
    /// Number of extended regions chained into this row (see MatchedRegion::n_chained).
    pub region_n_chained: u32,
    /// Longest run of agreeing positions in the region (see MatchedRegion::run_length).
    pub region_run_length: u32,
    /// Chance that two positions of this pair share a class (see MatchedRegion::pr_same).
    pub region_pr_same: Option<f64>,
    /// Expected number of runs at least region_run_length long by chance (see
    /// MatchedRegion::run_evalue).
    pub region_run_evalue: Option<f64>,
    /// region_run_evalue x (1 + region_pr_same) / 2 (see MatchedRegion::run_evalue_midp).
    pub region_run_evalue_midp: Option<f64>,
    /// region_ka_evalue when present, otherwise region_run_evalue times the step factor
    /// (see MatchedRegion::evalue). Empty only when neither can be computed.
    pub region_evalue: Option<f64>,
    /// `ka`, `ka_chain` or `run_step`: which E-value region_evalue is.
    pub region_evalue_source: Option<EvalueSource>,
}

impl SearchResultCsv {
    /// Create a CSV row from a SearchResult and a MatchedRegion
    /// WHY: Every CSV row must have matched region data. This method combines the SearchResult
    /// similarity metrics with a specific matched region to create one CSV row. Each SearchResult
    /// will produce multiple CSV rows (one per matched region), with all similarity metrics
    /// repeated for each region.
    pub fn from_result_and_region(
        result: &SearchResult,
        region: &MatchedRegion,
        remove_low_complexity: bool,
    ) -> Self {
        // See the matching debug_assert in ProteinSearcher::compare: a region shorter than
        // ksize should never exist, and saturating_sub would otherwise hide that as a silent
        // region_n_shared_kmers = 1 instead of a loud failure.
        debug_assert!(
            region.length >= result.ksize,
            "region shorter than ksize: length={}, ksize={}",
            region.length,
            result.ksize
        );
        Self {
            query_name: result.query_name.clone(),
            query_md5: result.query_md5.clone(),
            target_name: result.target_name.clone(),
            target_md5: result.target_md5.clone(),
            containment: result.containment,
            n_intersecting_hashes: result.n_intersecting_hashes,
            ksize: result.ksize,
            scaled: result.scaled,
            moltype: result.moltype.clone(),
            remove_low_complexity,
            jaccard: result.jaccard,
            max_containment: result.max_containment,
            average_abund: result.average_abund,
            median_abund: result.median_abund,
            std_abund: result.std_abund,
            containment_target_in_query: result.containment_target_in_query,
            f_weighted_target_in_query: result.f_weighted_target_in_query,
            query_tfidf: result.query_tfidf,
            coverage_score: result.coverage_score,
            mean_matched_kmer_freq: result.mean_matched_kmer_freq,
            sum_matched_kmer_freq: result.sum_matched_kmer_freq,
            query_expected_shared_kmers: result.query_expected_shared_kmers,
            query_enrichment: result.query_enrichment,
            joint_kmer_freq: result.joint_kmer_freq,
            region_search_space: result.region_search_space,
            db_n_targets: result.db_n_targets,
            db_n_kmers: result.db_n_kmers,
            run_n_queries: result.run_n_queries,
            pr_same_from: result.pr_same_from,
            region_start: region.start,
            region_end: region.end,
            region_subseq: region.subseq.clone(),
            target_start: region.target_start,
            target_end: region.target_end,
            target_subseq: region.target_subseq.clone(),
            moltype_seq: region.moltype_seq.clone(),
            region_length: region.length,
            region_n_shared_kmers: region.n_shared,
            region_expected_shared_kmers: region.expected_shared_kmers,
            region_enrichment: region.enrichment,
            region_tfidf: region.tfidf,
            region_mean_idf: region.mean_idf,
            region_n_mismatches: region.n_mismatches,
            region_ka_bits: region.ka_bits,
            region_ka_evalue: region.ka_evalue,
            region_n_chained: region.n_chained,
            region_run_length: region.run_length,
            region_pr_same: region.pr_same,
            region_run_evalue: region.run_evalue,
            region_run_evalue_midp: region.run_evalue_midp,
            region_evalue: region.evalue,
            region_evalue_source: region.evalue_source,
        }
    }
}

/// Search result for a single query-target pair
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SearchResult {
    /// Query sequence name
    pub query_name: String,

    /// Query sequence MD5 hash
    pub query_md5: String,

    /// Target sequence name
    pub target_name: String,

    /// Target sequence MD5 hash
    pub target_md5: String,

    /// Fraction of the query's k-mers found in the target, the readings of one window
    /// counted once (see `n_kmers`).
    pub containment: f64,

    /// Number of intersecting k-mers
    pub n_intersecting_hashes: usize,

    /// K-mer size used
    pub ksize: u32,

    /// Scaled factor used
    pub scaled: u32,

    /// Molecular type (hp, dayhoff, protein)
    pub moltype: String,

    /// Shared k-mers over the union of both sketches' k-mers, counted as `containment` is.
    pub jaccard: f64,

    /// Maximum containment (max of query->target and target->query containment)
    pub max_containment: f64,

    /// Average abundance of intersecting k-mers
    pub average_abund: f64,

    /// Median abundance of intersecting k-mers
    pub median_abund: f64,

    /// Standard deviation of abundance of intersecting k-mers
    pub std_abund: f64,

    /// Fraction of the target's k-mers found in the query, counted as `containment` is.
    pub containment_target_in_query: f64,

    /// Weighted fraction of target in query
    pub f_weighted_target_in_query: f64,

    /// TF-IDF score for the query signature against the target database
    pub query_tfidf: f64,

    /// Folddisco's coverage score for this hit (Kim, Mirdita and Steinegger, 2025):
    /// the sum of `ln(N / freq_target(h))` over the k-mers shared with the target, times
    /// `L^-0.5`, where L is the target length in residues. The sum rewards rare shared
    /// k-mers; the length term stops long targets that share many k-mers by chance from
    /// ranking high. Unlike `query_tfidf`, this changes from target to target. 0.0 without
    /// database context or when the target stores no sequence.
    pub coverage_score: f64,

    /// Mean frequency of matched k-mers in the target database: mean(freq_target[h]/N) over intersection.
    /// Higher = matched k-mers are common in the target DB (less discriminative).
    pub mean_matched_kmer_freq: f64,

    /// Sum of target-DB frequencies for matched k-mers: Σ freq_target[h]/N over intersection.
    /// Higher = matched k-mers are collectively more common in the target DB.
    pub sum_matched_kmer_freq: f64,

    /// Expected number of shared k-mers by chance with this target, given its size: for each
    /// query k-mer, the chance that a protein with as many k-mers as this target contains it,
    /// summed. See `ProteinSearcher::calculate_expected_shared_kmers`.
    pub query_expected_shared_kmers: f64,

    /// Fold-enrichment: n_intersecting_hashes / query_expected_shared_kmers.
    /// Higher = more k-mers matched than expected by chance given target DB composition.
    pub query_enrichment: f64,

    /// Joint k-mer frequency: Σ freq_query[h] * freq_target[h] for h in intersection.
    /// Dot product of query and target frequency vectors over shared k-mers (two-pass;
    /// 0.0 if query frequencies not provided via set_query_frequencies()).
    pub joint_kmer_freq: f64,

    /// Number of positions in this query where a region could have started:
    /// `query_length - ksize + 1`. Regions are chosen after the fact (the best-looking
    /// gapless run of shared k-mers is kept), so a p-value computed on one region looks better
    /// than it should unless it is corrected by how many candidate positions it was chosen
    /// from. This is that count. 0 when raw sequences are not stored.
    pub region_search_space: usize,

    /// Number of target signatures searched.
    pub db_n_targets: usize,

    /// Total k-mer occurrences across the database: the sum, over every distinct k-mer hash,
    /// of how many signatures contain that hash. Used as a stand-in for total residue count,
    /// which the index does not currently store.
    pub db_n_kmers: usize,

    /// Number of queries in this search run. Reported for anyone who wants to correct for
    /// having tested many queries in one run (a family-wise error rate correction). Not
    /// folded into any p-value here: a hit's reported significance must not change depending
    /// on what other queries happened to run alongside it in the same invocation.
    pub run_n_queries: usize,

    /// The `--pr-same-from` rule each region's `pr_same` was counted by in this search
    /// (`ProteinSearcher::pr_same_scope`). Reported per row, like `db_n_targets`, so a
    /// results file says which rule its E-values were made with.
    pub pr_same_from: PrSameScope,

    /// 1 or more regions of 1+ k-mers overlapping between query and target
    pub matched_regions: Vec<MatchedRegion>,
}

/// A region of k-mer overlap between the query and target sequences.
/// We use u16 (up to 65,535) for the integer indexing as the largest protein as of
/// Nov 2025 is PKZILLA-1 which is 45,212 amino acids long
/// Source: https://en.wikipedia.org/wiki/Prymnesin-1
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MatchedRegion {
    /// Query sequence name
    pub query_name: String,

    /// Start position of this region in the query sequence
    pub start: u32,

    /// End position of this region in the query sequence
    pub end: u32,

    /// Query subsequence (stitched k-mers)
    pub subseq: String,

    /// Target sequence name
    pub target_name: String,

    /// Target sequence start position
    pub target_start: u32,

    /// Target sequence end position
    pub target_end: u32,

    /// Target subsequence (stitched k-mers)
    pub target_subseq: String,

    /// Encoded sequence (hp/dayhoff/protein encoding)
    pub moltype_seq: String,

    // One of "protein20", "dayhoff6", or "hp"
    pub moltype: MolType,

    /// Length of the match
    pub length: u32,

    /// Number of k-mers in the sketch that fall inside this region and are shared with the
    /// target. At scaled=1 every k-mer is in the sketch, so for a region as
    /// `find_matched_regions` emits it this is `length - ksize + 1`. At scaled>1 only
    /// sampled k-mers are, so it is smaller: the region spans the whole exact match, but
    /// only the sampled k-mers count as observations. Extension (see `extend_regions`) adds
    /// residues that were not shared k-mers, so on an extended region it is smaller than
    /// that formula too. `enrichment` divides this by `expected_shared_kmers`, which is
    /// summed over the same sampled k-mers, so the two stay on the same footing.
    pub n_shared: u32,

    /// Encoded positions inside the region where query and target disagree. Zero unless the
    /// region was extended with a mismatch penalty.
    pub n_mismatches: u32,

    /// Expected number of shared k-mers by chance within this region: for every query k-mer
    /// whose start position falls inside this region, sum how often that k-mer's hash appears
    /// across the database, divided by the number of signatures in the database. 0.0 without
    /// DB context.
    ///
    /// The frequencies used are averaged over the whole database, not this region's own local
    /// composition. A region sitting in an unusual stretch of the protein (for example, an
    /// unusually hydrophobic stretch) looks more enriched than it should, because it is
    /// compared against the database average rather than against similar local sequence.
    pub expected_shared_kmers: f64,

    /// Fold-enrichment scoped to this region: n_shared / expected_shared_kmers. 0.0 without DB
    /// context or when expected_shared_kmers is 0.
    pub enrichment: f64,

    /// TF-IDF scoped to this region: the sum, over every k-mer window inside the region that
    /// the query shares with the target on the region's diagonal, of `ln(N / freq_target(h))`
    /// for the reading `h` the two share there, with term frequency fixed at 1, the same
    /// weighting `SearchResult::query_tfidf` applies to the whole query. So it is the summed
    /// rarity of the k-mers that make up the match. Each window counts once: where an
    /// ambiguous residue gives the query several readings, only the one the target holds
    /// counts, and where both hold an ambiguous residue and share several readings, the
    /// smallest IDF of those counts (see `ProteinSearcher::shared_window_idf`). A window the
    /// target does not share adds 0. 0.0 without DB context.
    ///
    /// This is not independent evidence from `expected_shared_kmers`: both are built from the
    /// same per-position `freq_target(h) / N`, one summing it linearly and the other summing
    /// its negative log. It also grows with region length the same way `n_shared` does.
    pub tfidf: f64,

    /// `tfidf / n_shared`: the average rarity of one k-mer in this region, so a short run of
    /// rare k-mers and a long run of common ones can be told apart without the length term.
    /// 0.0 without DB context.
    pub mean_idf: f64,
    /// Karlin-Altschul bit score of the region as an ungapped alignment in the encoded
    /// alphabet: (lambda * S - ln K) / ln 2, where S = matches - penalty * mismatches over the
    /// region and lambda is the root of pr_same e^lambda + (1 - pr_same) e^(-penalty lambda)
    /// = 1 at the region's `pr_same` (Karlin & Altschul 1990; local composition after
    /// Schaffer et al. 2001). Zero when the expected score per position is not negative, which is
    /// what two hydrophobic runs or two low-complexity stretches look like: no positive
    /// lambda exists, so no length of agreement counts as evidence. Requires an extension
    /// penalty (`ExtensionParams`), since the score's mismatch term is the penalty; 0.0
    /// otherwise.
    pub ka_bits: f64,

    /// How many extended regions this row is a chain of (see `chain_regions`). 1 for a region
    /// that stands alone, which is every region unless `--chain-max-gap` is set.
    pub n_chained: u32,

    /// Karlin-Altschul E-value for `ka_bits` against the searched database:
    /// K * m * n * exp(-lambda * S), with m the query's encoded length and n the database's
    /// residues (`ProteinSearcher::db_n_residues`), the same n as `run_evalue`. K is
    /// `KaParams::k`, fitted on the index for the alphabet, penalty, give-up margin and
    /// `--scaled` in use, with the same n: K absorbs the scaled factor, so a K measured at
    /// one `--scaled` does not carry to another. With a K fitted on `KaArea::ScoreLength`,
    /// `evalue::search_area` stands in for m * n. For a chain it is the sum
    /// P-value times the number of targets (see `chain_regions`). None without extension,
    /// without DB context, when the region's own pr_same gives no positive lambda (then no
    /// score is surprising and there is no number to report), or when there is no K.
    pub ka_evalue: Option<f64>,

    /// Length of the longest run of agreeing positions inside the region, on its diagonal:
    /// L in `run_evalue`. Agreement is the rule exact regions are found with
    /// (`residues_agree`), so for an exact region this is `length`. For an extended region
    /// it is the longest stretch with no mismatch. For a chain it is the longest of its
    /// members'.
    pub run_length: u32,

    /// Chance that one query position and one target position fall in the same class, as
    /// `PrSameScope` says: from the region's agreeing positions (`Region`,
    /// `region_pr_same`), the same times the overlap of the two proteins' compositions
    /// (`RegionScaled`, `region_pr_same_scaled`), the same times that overlap raised to the
    /// whole proteins' share of the counts (`RegionLengthScaled`,
    /// `region_pr_same_length_scaled`), the region's agreeing positions with the database's
    /// composition for both proteins (`RegionDatabase`, `database_classes`), or the two
    /// whole proteins' class compositions (`Pair`, `match_probability`). None when either
    /// sequence is not stored, and for a region outside either stored sequence under the
    /// four region rules.
    pub pr_same: Option<f64>,

    /// Expected number of runs at least `run_length` long between an unrelated query and
    /// the database: pr_same^run_length ((1 - pr_same) m n + n_targets (m - 1) + n), with m
    /// the query length and n the database's residues (`ProteinSearcher::db_n_residues`).
    /// See `evalue::run_evalue`. None without `pr_same`, or when `run_length` is 0 because
    /// the region could not be measured (see `measure_runs`).
    pub run_evalue: Option<f64>,

    /// `run_evalue` x (1 + pr_same) / 2, the mid-p run E-value (`evalue::run_evalue_midp`).
    /// A cut on `run_evalue` lets through fewer chance runs than it says, because run lengths
    /// are whole numbers; this moves the cut halfway along one step. Reported beside
    /// `run_evalue`, never in `evalue`. None whenever `run_evalue` is.
    pub run_evalue_midp: Option<f64>,

    /// The E-value to rank and filter by: `ka_evalue` when there is one, otherwise `run_evalue`
    /// times the step factor, (1 - pr_same) / ln(1 / pr_same) (`evalue::run_evalue_step`). Run
    /// lengths are whole numbers, so a cut at `run_evalue` 10 passes on average 7.2 chance runs
    /// with two classes and 3.3 at protein20, not 10. The step factor makes it 10 on average
    /// over where the cut falls; one set of proteins can still differ by alphabet (see
    /// `region_run_evalue_on_2mer_shuffled_decoys`). Never
    /// the smaller of the Karlin-Altschul and run values, since picking the better of two tests
    /// makes a region look more significant than either test says. None only when neither can be
    /// computed.
    pub evalue: Option<f64>,

    /// Which of the two `evalue` is (see `EvalueSource`).
    pub evalue_source: Option<EvalueSource>,
}

/// Expected number of k-mers a query shares by chance with an unrelated target:
///
/// ```text
/// μ = Σ over query k-mers h of  1 - (1 - f(h))^r
///
/// f(h)  share of database proteins that hold h          (one entry of `shares`)
/// r     target's k-mers / mean k-mers per database protein   (`size_ratio`)
/// μ     the mean of the Poisson that gives the whole-protein p-value (not an E-value)
/// ```
///
/// Each term is the chance that the target holds h. Summing chances gives the expected
/// count without assuming the k-mers are independent (linearity of expectation).
///
/// Where the term comes from. Model an unrelated protein with m distinct k-mers as m
/// independent draws, each equal to h with probability q(h); it holds h with probability
/// 1 - (1 - q)^m. The index stores f(h), not q(h), so q(h) is set so that a protein of mean
/// size m̄ holds h with probability f(h): 1 - (1 - q)^m̄ = f, so 1 - q = (1 - f)^(1/m̄).
/// For the target, m = m_t: 1 - (1 - f)^(m_t/m̄) = 1 - (1 - f)^r.
///
/// At r = 1 the term is f(h). For a rare k-mer it
/// is about r * f(h): twice the size, twice the chance. It never passes 1, where r * f(h)
/// would (f = 0.05, r = 48: 2.4 against 0.91).
///
/// Approximate in two ways: repeated stretches make a protein's k-mers cluster, and fitting
/// q(h) at the mean size underestimates it slightly for common k-mers, because f(h) is
/// really an average over proteins of every size. On the human proteome the observed /
/// expected count stays between 0.81 and 1.07 across target lengths, where with f(h) alone
/// it climbs from 0.21 to 2.82:
/// `docs/images/expected_vs_observed_by_length_ced9_p66_human.png`.
fn expected_shared_kmers(shares: impl Iterator<Item = f64>, size_ratio: f64) -> f64 {
    // ln_1p and exp_m1 keep a rare k-mer's precision: 1 - f rounds to 1 for f below about
    // 1e-16, and then (1 - f)^r would give exactly 0.
    shares.map(|f| -(size_ratio * (-f).ln_1p()).exp_m1()).sum()
}

/// How many hashes each target's sketch holds: the number of protein ID lists that name it.
fn count_target_hashes(kmer_protein_index: &KmerProteinIndex, n_targets: usize) -> Vec<u32> {
    let mut counts = vec![0u32; n_targets];
    for shard in 0..kmer_protein_index.n_shards() {
        for (_, targets) in kmer_protein_index.shard(shard) {
            for &idx in targets {
                counts[idx as usize] += 1;
            }
        }
    }
    counts
}

/// P(X >= observed | lambda) via the Poisson survival function, 1 - CDF(observed - 1).
///
/// Returns 1.0 (no evidence) rather than erroring when there is no usable null: a lambda of
/// zero or an observation of zero leaves nothing to be surprised by, and `Poisson::new` rejects
/// non-positive or non-finite rates.
fn poisson_survival(observed: u32, lambda: f64) -> f64 {
    if observed == 0 || lambda <= 0.0 {
        return 1.0;
    }
    match Poisson::new(lambda) {
        Ok(dist) => (1.0 - dist.cdf((observed - 1) as u64)).max(0.0),
        Err(_) => 1.0,
    }
}

/// Observed over expected. 0.0 when there is no expectation to divide by, which reads as
/// "not computable" rather than the +inf the division would produce.
fn fold_enrichment(observed: u32, expected: f64) -> f64 {
    if expected > 0.0 {
        observed as f64 / expected
    } else {
        0.0
    }
}

/// Expected shared k-mers by chance within one region:
///
/// ```text
/// lambda = sum, over every query k-mer whose start position falls inside the region,
///          of freq_target(h) / N
/// ```
///
/// `freq_target(h)` is how many target signatures contain a k-mer with hash `h`, and `N` is the
/// total number of target signatures. Note there is no division by the region's length here:
/// each term in the sum is already a per-k-mer database frequency, and the sum has one term per
/// k-mer position inside the region. This is `ProteinSearcher::calculate_expected_shared_kmers`
/// for a target of mean size (r = 1), restricted to k-mer positions inside the region instead
/// of the whole query. It does not scale with the target's size, unlike the whole-query count:
/// see issue 139 in seanome/kmerseek.
///
/// The window is `[start, end - ksize + 1)`, not the region's full span: a k-mer belongs to the
/// region only if it fits entirely inside. That is what makes the count equal
/// `length - ksize + 1` at scaled=1.
///
/// `prefix` is `PreparedQuery::position_prefix`: `freq_target(h)/N` already summed by position,
/// one entry per query, built once regardless of how many targets or regions it is looked up
/// for. This turns the lookup into a difference of two prefix sums, O(1), instead of
/// the O(query k-mer count) rescan that computing lambda from scratch for every region on
/// every target would otherwise cost.
fn region_expectation(prefix: &[f64], start: u32, end: u32, ksize: usize) -> f64 {
    let last_index = prefix.len() - 1;
    let window_start = (start as usize).min(last_index);
    // A k-mer at p covers [p, p + ksize), so it fits inside [start, end) only when
    // p <= end - ksize. A span shorter than ksize holds no whole k-mer at all - saturating
    // here would wrongly admit position 0.
    let window_end = match (end as usize).checked_sub(ksize) {
        Some(last_start) => (last_start + 1).min(last_index),
        None => window_start,
    };
    prefix[window_end] - prefix[window_start]
}

/// Sum of `window_idf` over the k-mer windows inside `region` on its diagonal, the window
/// range `region_expectation` uses. A window the target does not share adds 0.
fn region_shared_idf(
    window_idf: &HashMap<(usize, usize), f64>,
    region: &MatchedRegion,
    ksize: usize,
) -> f64 {
    let (start, end) = (region.start as usize, region.end as usize);
    let target_start = region.target_start as usize;
    (start..(end + 1).saturating_sub(ksize))
        .filter_map(|p| window_idf.get(&(p, target_start + p - start)))
        .sum()
}

impl MatchedRegion {
    /// A region between `query_name` and `target_name` before it is compared against the
    /// database: every score field at its "no evidence" value and every span field empty,
    /// for the caller to fill with struct update syntax. The one place those defaults live.
    fn unscored(query_name: &str, target_name: &str, moltype: &MolType) -> Self {
        Self {
            query_name: query_name.to_string(),
            start: 0,
            end: 0,
            subseq: String::new(),
            target_name: target_name.to_string(),
            target_start: 0,
            target_end: 0,
            target_subseq: String::new(),
            moltype: moltype.clone(),
            moltype_seq: String::new(),
            length: 0,
            n_shared: 0,
            n_mismatches: 0,
            expected_shared_kmers: 0.0,
            enrichment: 0.0,
            tfidf: 0.0,
            mean_idf: 0.0,
            ka_bits: 0.0,
            n_chained: 1,
            ka_evalue: None,
            run_length: 0,
            pr_same: None,
            run_evalue: None,
            run_evalue_midp: None,
            evalue: None,
            evalue_source: None,
        }
    }

    /// Set `evalue` and `evalue_source` from `ka_evalue`, or else from `run_step`, the run
    /// E-value times the step factor (`evalue::run_evalue_step`).
    fn choose_evalue(&mut self, run_step: Option<f64>) {
        let ka_source = if self.n_chained > 1 { EvalueSource::KaChain } else { EvalueSource::Ka };
        (self.evalue, self.evalue_source) = match (self.ka_evalue, run_step) {
            (Some(e), _) => (Some(e), Some(ka_source)),
            (None, Some(e)) => (Some(e), Some(EvalueSource::RunStep)),
            (None, None) => (None, None),
        };
    }
}

impl Display for MatchedRegion {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "Query Name: {}", self.query_name)?;
        writeln!(f, "Match Name: {}", self.target_name)?;
        writeln!(f, "query: {} ({}-{})", self.subseq, self.start, self.end)?;
        writeln!(f, "alpha: {}", self.moltype_seq)?;
        write!(f, "match: {} ({}-{})", self.target_subseq, self.target_start, self.target_end)
    }
}

/// Search statistics for TF-IDF and probability calculations
#[derive(Debug, Clone)]
pub struct SearchStats {
    /// Total number of signatures in the database
    pub total_signatures: usize,
    /// The database's k-mer-to-protein index: each hash maps to IDs of proteins
    /// containing this k-mer. The length of a k-mer's protein ID list is its frequency.
    /// `search_one` compares a query only with proteins that share a k-mer.
    pub kmer_protein_index: Arc<KmerProteinIndex>,
}

/// Pre-computed query data for efficient batch searching
///
/// WHY: This struct encapsulates all the query-specific data that needs to be computed once
/// per query and reused across many target comparisons. Instead of passing 7 separate parameters
/// to `compare()`, we bundle them into a single struct. This makes the API cleaner and reduces
/// the chance of errors from passing incorrect parameters. The struct is designed for performance:
/// it pre-computes expensive operations (like extracting mins as a HashSet and calculating TF-IDF)
/// so they're only done once per query, not once per query-target pair.
pub struct PreparedQuery<'a> {
    /// Reference to the query sketch
    pub sketch: &'a ProteinSketch,
    /// Pre-computed minhash values as a HashSet for efficient intersection calculations
    pub mins: HashSet<u64>,
    /// K-mers the query holds, the readings of one window counted once (see `n_kmers`): the
    /// denominator of its containment.
    pub n_kmers: usize,
    /// Pre-computed TF-IDF score for the query
    pub tfidf: f64,
    /// Prefix sums of target-DB k-mer frequency by query position, indexed 0..=max_position.
    /// `position_prefix[p]` is the sum of freq_target(h)/N over every k-mer whose start
    /// position is < p. Lets `region_expectation` answer any region window in O(1) instead of
    /// rescanning every one of the query's k-mers per region per target (see
    /// `ProteinSearcher::build_position_prefix`).
    pub position_prefix: Vec<f64>,
    /// Class composition of the query's encoded sequence, for `pair_classes`. Built once
    /// here rather than once per candidate pair. None when the sketch
    /// carries no encoded sequence.
    pub composition: Option<ClassComposition>,
    /// With `ProteinSearcher::set_seg_mask`, the query's SEG-masked residues as prefix
    /// counts (`masked_prefix`). None when masking is off or no raw sequence is stored.
    pub seg_masked: Option<Vec<u32>>,
    /// How many database signatures contain each of the query's k-mers, for the k-mers the
    /// database holds. Looked up once here: every k-mer a pair shares is one of these, and
    /// each lookup in the k-mer-to-protein index files is a binary search, which cost hp_lehninger2 k=19
    /// 10% more CPU when it ran once per shared k-mer per pair.
    db_frequency: HashMap<u64, usize>,
    /// Signatures in the database, the N of `idf`.
    total_signatures: usize,
    /// `evalue::search_area` of this query by score bin, each filled in when a region first
    /// needs it. Summing over the database's sequence lengths once per region instead would
    /// cost thousands of steps per region. Empty when places are counted as m n.
    places: Vec<OnceLock<f64>>,
}

/// Score bins whose places `PreparedQuery::places` keeps: x up to 256 nats. A region that
/// scores higher (about 92 identical residues in `protein20`) has its places summed each time.
const CACHED_PLACES_BINS: usize = 512;

impl PreparedQuery<'_> {
    /// How many database signatures contain `hash`; `None` if none does or the query does
    /// not hold it.
    pub fn kmer_frequency(&self, hash: u64) -> Option<usize> {
        self.db_frequency.get(&hash).copied()
    }

    /// Inverse document frequency of `hash`, as `SearchStats::idf`.
    pub fn idf(&self, hash: u64) -> Option<f64> {
        Some(idf(self.total_signatures, self.kmer_frequency(hash)?))
    }
}

/// ln(signatures / signatures containing the k-mer).
fn idf(total_signatures: usize, frequency: usize) -> f64 {
    (total_signatures as f64 / frequency as f64).ln()
}

impl SearchStats {
    /// How many database signatures contain `hash`; `None` if none does.
    pub fn kmer_frequency(&self, hash: u64) -> Option<usize> {
        self.kmer_protein_index.frequency(hash)
    }

    /// Inverse document frequency of `hash`, ln(signatures / signatures containing it);
    /// `None` if no signature contains it. Computed per lookup rather than stored, so
    /// there is no map of every k-mer in memory.
    pub fn idf(&self, hash: u64) -> Option<f64> {
        Some(idf(self.total_signatures, self.kmer_frequency(hash)?))
    }
}

/// Protein signature searcher
pub struct ProteinSearcher {
    index: ProteomeIndex,
    stats: SearchStats,
    /// Ordered list of target MD5 keys, indexed by u32 for the k-mer-to-protein index
    target_list: Vec<String>,
    /// Lazy signature cache: populated on demand from RocksDB during search_one().
    ///
    /// WHY: When on-demand loading is used (fast startup path), the same target protein
    /// may be a candidate for many queries. Without a cache, each query would trigger a
    /// separate RocksDB get() for the same signature. The DashMap cache is thread-safe,
    /// allowing concurrent reads from rayon's par_iter() in search_one(). Memory grows
    /// only as candidates are accessed — hot targets are cached, cold ones are never loaded.
    sig_cache: DashMap<String, ProteinSketch>,
    /// K-mer frequencies across the query proteome, set via set_query_frequencies() before
    /// searching. None = single-pass mode; joint_kmer_freq will be 0.0 for all results.
    query_kmer_frequencies: Option<HashMap<u64, usize>>,
    /// Total number of query sequences used to build query_kmer_frequencies.
    total_queries: usize,
    /// Total k-mer occurrences across the database: the sum, over every distinct k-mer hash,
    /// of how many signatures contain that hash. Computed once here and reused for every
    /// result, rather than per comparison, since summing it fresh would cost O(unique k-mers)
    /// on every candidate pair.
    db_n_kmers: usize,
    /// Residues in the database, n in `run_evalue` and in the Karlin-Altschul E-value and
    /// fit: `ProteomeIndex::total_residues`, counted
    /// when the index was built. Estimating it from the k-mer count instead came out low,
    /// since a k-mer that repeats within a target is counted once and low-complexity k-mers
    /// are left out: 0.47 of the real count at hp k=8 on the 25-protein test set, which made
    /// every run E-value half what it should be.
    db_n_residues: f64,
    /// Each database sequence length and how many sequences have it
    /// (`ProteomeIndex::sequence_length_counts`), for `evalue::search_area`. None for an index
    /// that stores none.
    length_counts: Option<Vec<(u32, u64)>>,
    /// The mean lengths of chance regions that go with the K `resolve_ka` returned last, when
    /// that K counts `KaArea::ScoreLength` places. None for a K that counts m n.
    ell_table: Option<EllTable>,
    /// The count the last `resolve_ka` was asked to fit with, for `search_area_line`.
    asked_area: KaArea,
    /// How many k-mer hashes each target's sketch holds, by target index: its protein ID list
    /// count, which equals the `target_mins.len()` `compare` uses for the chance overlap.
    /// Counted on first use, since it reads every protein ID list and only
    /// `--max-shared-kmer-pvalue` needs it.
    target_n_hashes: OnceLock<Vec<u32>>,
    /// Seed extension, set via `set_extension()`. None keeps every region an exact run.
    extension: Option<ExtensionParams>,
    /// Where each region's `pr_same` is counted from, set via `set_pr_same_scope()`.
    pr_same_scope: PrSameScope,
    /// The database's class statistics for `PrSameScope::RegionDatabase`: from the
    /// composition stored in the index, or None when it stores none it can use.
    database_classes: Option<PairClasses>,
    /// The `--pr-same-from` rule the index's fits were made with
    /// (`ProteomeIndex::pr_same_rule`), or None for one this version does not know. Its
    /// stored fits' K is used only while `pr_same_scope` is this rule.
    index_rule: Option<PrSameScope>,
    /// Drop shared k-mers that touch a low-complexity residue before regions are built,
    /// set via `set_seg_mask()`. See `seg::seg_mask`.
    seg_mask: bool,
}

/// The fewest shared k-mers a pair needs for its whole-protein Poisson tail to be at or below
/// a cutoff, for one query, cached by target size (targets of one size have one chance
/// overlap).
struct ChanceMinimum<'a> {
    searcher: &'a ProteinSearcher,
    query: &'a ProteinSketch,
    max_pvalue: f64,
    by_size: HashMap<u32, usize>,
}

impl<'a> ChanceMinimum<'a> {
    fn new(searcher: &'a ProteinSearcher, query: &'a ProteinSketch, max_pvalue: f64) -> Self {
        Self { searcher, query, max_pvalue, by_size: HashMap::new() }
    }

    /// Whether `shared` k-mers clear the cutoff for a target holding `target_n_hashes`.
    fn passes(&mut self, shared: usize, target_n_hashes: u32) -> bool {
        shared >= self.minimum(target_n_hashes)
    }

    /// Smallest count whose Poisson tail, at this pair's expected chance overlap, is at or
    /// below the cutoff. The tail falls as the count grows, so the first count that clears
    /// it is the minimum; counts past the query's own k-mers can never be reached.
    fn minimum(&mut self, target_n_hashes: u32) -> usize {
        let (searcher, query, max_pvalue) = (self.searcher, self.query, self.max_pvalue);
        *self.by_size.entry(target_n_hashes).or_insert_with(|| {
            let lambda = searcher.calculate_expected_shared_kmers(query, target_n_hashes as usize);
            let most = query.signature().minhash.mins().len() + 1;
            (1..most).find(|&n| poisson_survival(n as u32, lambda) <= max_pvalue).unwrap_or(most)
        })
    }
}

/// Puts results in one fixed order, so the same search writes the same CSV on every run.
///
/// Candidates are compared in parallel over a `HashSet`, so they arrive in a different order
/// each time. Results go by containment (highest first), then query md5, then target md5.
/// Each result's regions go by query start, then target start, then the two ends.
pub fn sort_results(results: &mut [SearchResult]) {
    for result in results.iter_mut() {
        result.matched_regions.sort_by_key(|r| (r.start, r.target_start, r.end, r.target_end));
    }
    results.sort_by(|a, b| {
        b.containment
            .total_cmp(&a.containment)
            .then_with(|| a.query_md5.cmp(&b.query_md5))
            .then_with(|| a.target_md5.cmp(&b.target_md5))
    });
}

/// `path` as one word of a shell command: in single quotes when it holds a character the shell
/// could read as something else, such as a space.
fn shell_quoted(path: &str) -> String {
    let plain = |c: char| c.is_alphanumeric() || "/._-+=:@%,".contains(c);
    if !path.is_empty() && path.chars().all(plain) {
        return path.to_string();
    }
    format!("'{}'", path.replace('\'', r"'\''"))
}

impl ProteinSearcher {
    /// Extend every matched region past its exact seed with these parameters. Off by default.
    /// A K in them is used with the count of places the last `resolve_ka` set, so take it
    /// from there, and prepare queries (`prepare_query`) after that call.
    pub fn set_extension(&mut self, params: Option<ExtensionParams>) {
        self.extension = params;
    }

    /// Count each region's `pr_same` from where `scope` says. See `PrSameScope`. A searcher
    /// starts with the index's stored rule (`index_pr_same_rule`), or `RegionLengthScaled`
    /// when the rule is unknown. With another rule the K of the index's stored fits does
    /// not apply, and `resolve_ka` does not use it; their penalty and give-up margin still
    /// choose how regions are extended, since neither depends on Pr(same).
    /// `RegionDatabase` is refused when the index holds no usable class composition: every
    /// region would be left without a `pr_same`, and so without a run E-value.
    pub fn set_pr_same_scope(&mut self, scope: PrSameScope) -> IndexResult<()> {
        if scope == PrSameScope::RegionDatabase && self.database_classes.is_none() {
            return Err(self.no_composition_error());
        }
        self.pr_same_scope = scope;
        Ok(())
    }

    /// Why `RegionDatabase` cannot be used on this index, and what to run.
    fn no_composition_error(&self) -> IndexError {
        let path = self.index.path().display();
        let message = match self.index.class_composition() {
            StoredComposition::Empty => format!(
                "--pr-same-from region-database needs the database's class composition, but \
                 the index at {path} holds no sequences to count it from"
            ),
            _ => format!(
                "--pr-same-from region-database needs the database's class composition, and \
                 the index at {path} stores none it can use (it was made by kmerseek 0.5.1 \
                 or earlier, or its class counts do not add up to its residue count). Count \
                 and store it with `kmerseek calibrate --target {path} --ka-queries 0`, which \
                 changes nothing else in the index"
            ),
        };
        anyhow::anyhow!(message).into()
    }

    /// Where each region's `pr_same` is counted from in this search.
    pub fn pr_same_scope(&self) -> PrSameScope {
        self.pr_same_scope
    }

    /// The `--pr-same-from` rule the index's fits were made with, or None for one this
    /// version does not know (`ProteomeIndex::pr_same_rule`).
    pub fn index_pr_same_rule(&self) -> Option<PrSameScope> {
        self.index_rule
    }

    /// Whether the K of the index's stored fits applies to this search: its Pr(same) rule
    /// is the one they were made with.
    pub fn stored_fits_apply(&self) -> bool {
        self.index_rule == Some(self.pr_same_scope)
    }

    /// Whether the index stores the database's class composition, which
    /// `PrSameScope::RegionDatabase` needs.
    pub fn has_database_composition(&self) -> bool {
        self.database_classes.is_some()
    }

    /// Make sure the index stores the database's class composition, which
    /// `PrSameScope::RegionDatabase` needs. An index built by this version counted it while
    /// it was built, and nothing is done. One saved by kmerseek 0.5.1 or earlier has none,
    /// nor does one whose counts do not add up to its residue count: its classes are
    /// counted on every stored sequence and stored
    /// (`ProteomeIndex::count_and_store_class_counts`), which needs the index open
    /// read-write. An index that holds no sequences still has no composition afterwards.
    pub fn ensure_database_composition(&mut self) -> IndexResult<()> {
        if self.database_classes.is_some() {
            return Ok(());
        }
        if self.index.class_composition() == StoredComposition::Missing {
            self.index.count_and_store_class_counts()?;
        }
        self.database_classes = stored_database_classes(&self.index);
        Ok(())
    }

    /// Mask low-complexity residues of query and target with SEG before regions are built:
    /// a shared k-mer that touches a masked residue on either side seeds nothing. Off by
    /// default. Needs scaled 1, where a region is a run of consecutive shared k-mers.
    pub fn set_seg_mask(&mut self, on: bool) {
        self.seg_mask = on;
    }

    /// Fit r_database and K of this index for one mismatch penalty and give-up margin by searching
    /// `n_queries` calibration queries built from the index's own sequences (`DecoyNull`)
    /// and reading the slope and intercept off ln(regions with score S) against S
    /// (`fit_scores`), the related pairs cut off.
    ///
    /// Filters are wide open (one shared k-mer, no E-value cap) so the curve holds every
    /// region the procedure can produce; a filter a search adds only removes regions and
    /// makes its E-values conservative. A query's hits on its own database entry are left
    /// out. The searcher's extension setting is restored afterwards.
    pub fn calibrate_ka(
        &mut self,
        settings: KaCalibrationSettings,
    ) -> IndexResult<KaCalibrationReport> {
        let previous = self.extension;
        let previous_ell = self.ell_table.take();
        // K = 1 and r_database = 1, so a region's `ka_bits` x ln 2 is lambda S.
        self.extension = Some(ExtensionParams {
            scoring: settings.scoring,
            ka: Some(KaParams { k: 1.0, r_database: 1.0 }),
            chain_max_gap: 0,
            chain_max_shift: 0,
        });
        let report = self.run_calibration(settings);
        self.extension = previous;
        self.ell_table = previous_ell;
        report
    }

    fn run_calibration(&self, settings: KaCalibrationSettings) -> IndexResult<KaCalibrationReport> {
        let KaCalibrationSettings {
            scoring,
            null,
            reference,
            reference_shuffles,
            n_queries,
            seed,
            area,
        } = settings;
        let (queries, match_probability) = self.calibration_queries(null, n_queries, 1, seed)?;
        let region_bins = self.calibration_bins(&queries);
        let bins = &region_bins.counts;
        // For the database null the fit stops where the counts rise above the same queries
        // shuffled (`reference`), each of them `reference_shuffles` times.
        let (fit, n_reference_queries, n_reference_regions) = if null == DecoyNull::Database {
            let (shuffled, _) =
                self.calibration_queries(reference, n_queries, reference_shuffles, seed)?;
            let reference_bins = self.calibration_bins(&shuffled).counts;
            (
                fit_bins_with_reference(bins, &reference_bins),
                shuffled.len(),
                reference_bins.n_regions() as usize,
            )
        } else {
            (fit_bins(bins), 0, 0)
        };
        let n_queries = queries.len();
        let query_residues: u64 =
            queries.iter().map(|(_, q)| q.get_raw_sequence().map_or(0, |r| r.len() as u64)).sum();
        let database_residues = self.db_n_residues as u64;
        let lambda_analytic = karlin_altschul_lambda(match_probability, scoring.mismatch_penalty);
        let by_places = match &fit {
            Some(fit) if area == KaArea::ScoreLength => {
                self.fit_by_places(fit, &region_bins, &queries)
            }
            _ => None,
        };
        let mut fitted = fit.map(|fit| KaCalibration {
            scoring,
            null,
            seed,
            n_queries,
            query_residues,
            database_residues,
            n_regions: bins.n_regions() as usize,
            match_probability,
            lambda_analytic,
            // The fit ran on x / BIN_WIDTH, so its slope per bin is r_database x width.
            r_database: fit.lambda / BIN_WIDTH,
            // ln(regions in the bin at x) = ln(K L N (1 - e^(-r_database w))) - r_database x,
            // and r_database w is the fit's slope per bin.
            k: fit.ln_intercept.exp()
                / (query_residues as f64 * database_residues as f64 * (1.0 - (-fit.lambda).exp())),
            bin_width: BIN_WIDTH,
            score_lo: fit.score_lo,
            score_hi: fit.score_hi,
            bend_score: fit.bend_score,
            rms_residual: fit.rms_residual,
            survival: fit.survival,
            reference_survival: fit.reference_survival,
            reference_lambda: fit.reference_lambda,
            reference: (null == DecoyNull::Database).then_some(reference),
        });
        let score_length = by_places.map(|(places_fit, score_length)| {
            if let Some(fitted) = &mut fitted {
                fitted.k = places_fit.k;
                fitted.r_database = places_fit.r_database;
                fitted.rms_residual = places_fit.rms_residual;
            }
            score_length
        });
        Ok(KaCalibrationReport {
            fitted,
            match_probability,
            n_queries,
            n_regions: bins.n_regions() as usize,
            n_reference_queries,
            n_reference_regions,
            score_length,
        })
    }

    /// K and r_database fitted with `KaArea::ScoreLength` places, on the bins `fit` was read
    /// from, and the mean region lengths they go with. The bins are chosen by raw counts; each
    /// is then divided by its places, `search_area` summed over `queries` at the bin's mean
    /// region length. None when the index stores no sequence lengths, or `EllTable::new` or
    /// `fit_area` finds too little to work with.
    fn fit_by_places(
        &self,
        fit: &ScoreFit,
        regions: &RegionBins,
        queries: &[(String, ProteinSketch)],
    ) -> Option<(AreaFit, ScoreLengthCalibration)> {
        let length_counts = self.length_counts.as_ref()?;
        let ell = EllTable::new(regions, fit.score_lo, fit.score_hi)?;
        let query_lengths: Vec<f64> = queries.iter().map(|(_, q)| class_length(q)).collect();
        // The sum of `search_area` over the queries; the database's factor is the same in each.
        let places_in = |bin: i64| -> f64 {
            let ell = ell.ell(bin);
            let queries: f64 = query_lengths.iter().map(|&m| query_places(m, ell)).sum();
            queries * database_places(length_counts, ell)
        };
        let points: Vec<(i64, f64, f64)> =
            fit.window.iter().map(|&(bin, n)| (bin, n as f64, places_in(bin))).collect();
        let places_fit = fit_area(&points)?;
        let places = fit.survival.par_iter().map(|&(bin, _)| (bin, places_in(bin))).collect();
        Some((places_fit, ScoreLengthCalibration { ell, places }))
    }

    /// The calibration queries, each with the md5 of the database entry it came from, and
    /// the database's match probability read off at least `COMPOSITION_SAMPLE` targets.
    ///
    /// `target_list` comes out of a DashMap, whose order changes from run to run, so the
    /// sample is drawn from the md5s in sorted order to make the fit reproducible.
    /// `repeats` decoys are made from each sequence picked, not one, so the reference
    /// curve can be filled in without searching a different part of the database than the
    /// real curve did: the same sequences, shuffled `repeats` times over.
    fn calibration_queries(
        &self,
        null: DecoyNull,
        n_queries: usize,
        repeats: usize,
        seed: u64,
    ) -> IndexResult<(Vec<(String, ProteinSketch)>, f64)> {
        let mut md5s: Vec<&String> = self.target_list.iter().collect();
        md5s.sort_unstable();
        let mut rng = SplitMix64::new(seed);
        let picks = rng.sample_indices(md5s.len(), n_queries.max(COMPOSITION_SAMPLE));
        let wanted = n_queries.saturating_mul(repeats.max(1));
        let mut queries = Vec::with_capacity(wanted);
        // A fixed-order array, not a HashMap: summing a map's values in its random order
        // could change the last bit of the match probability from run to run.
        let mut class_counts = [0u64; 256];
        for idx in picks {
            let md5 = md5s[idx].clone();
            let Some(target) = self.target_sketch(&md5)? else { continue };
            if let Some(classes) = class_sequence(&target) {
                for &b in classes {
                    class_counts[b as usize] += 1;
                }
            }
            for _ in 0..repeats.max(1) {
                if queries.len() >= wanted {
                    break;
                }
                if let Some(query) = self.decoy_from_target(&target, null, &mut rng)? {
                    queries.push((md5.clone(), query));
                }
            }
        }
        let total = class_counts.iter().sum::<u64>().max(1) as f64;
        let composition: ClassComposition = std::array::from_fn(|i| class_counts[i] as f64 / total);
        let match_probability = match_probability(&composition, &composition);
        Ok((queries, match_probability))
    }

    /// The filters calibration searches with: every candidate target and every region is
    /// kept, so the fit sees the whole score distribution.
    fn calibration_filters() -> SearchFilters {
        SearchFilters {
            threshold: 0.0,
            min_shared_kmers: 1,
            max_evalue: f64::INFINITY,
            max_kmer_targets: None,
            max_shared_kmer_pvalue: None,
        }
    }

    /// Normalised score x = lambda S of every region the calibration queries produce,
    /// in units of `BIN_WIDTH`, a query's own database entry excluded. The searcher runs
    /// with K = 1 and r_database 1 during calibration, so a region's `ka_bits` x ln 2 is
    /// exactly lambda S with the closed-form lambda of the region's `pr_same`.
    /// Each region's length is added to its bin too, for `EllTable`.
    fn calibration_bins(&self, queries: &[(String, ProteinSketch)]) -> RegionBins {
        let filters = Self::calibration_filters();
        // One result per stored sequence (`candidate_results` adds no repeated-name copies),
        // so a sequence held by several entries counts its regions once.
        // Queries and their candidate targets both run in parallel, and each target's regions
        // are counted into that thread's bins and dropped as soon as it is compared, so memory
        // holds one result per thread plus the bins. Holding the scores, or every query's
        // results at once, grows with the database: under cys2 the fit on a full Swiss-Prot
        // was killed at 700 GB (2024-kmerseek-analysis PR 145).
        queries
            .par_iter()
            .map(|(source_md5, query)| {
                let prepared = self.prepare_query(query);
                self.candidate_results(&prepared, &filters, queries.len())
                    .filter(|r| &r.target_md5 != source_md5)
                    .fold(RegionBins::default, |mut bins, r| {
                        for region in &r.matched_regions {
                            let x = region.ka_bits * std::f64::consts::LN_2;
                            bins.add(x / BIN_WIDTH, region.length);
                        }
                        bins
                    })
                    .reduce(RegionBins::default, RegionBins::merge)
            })
            .reduce(RegionBins::default, RegionBins::merge)
    }

    /// The calibration query for one target, built the way a search query would be, or
    /// None when the index did not store raw sequences.
    fn decoy_from_target(
        &self,
        target: &ProteinSketch,
        null: DecoyNull,
        rng: &mut SplitMix64,
    ) -> IndexResult<Option<ProteinSketch>> {
        let Some(raw) = target.get_raw_sequence() else { return Ok(None) };
        let decoy_seq = make_decoy(raw, null, rng);
        let mut decoy = ProteinSketch::new(
            &format!("{null}_{}", target.signature().name),
            self.index.ksize(),
            self.index.scaled(),
            self.index.moltype(),
        )?;
        decoy.set_remove_low_complexity(self.index.remove_low_complexity());
        decoy.add_protein(&decoy_seq, true)?;
        Ok(Some(decoy))
    }

    /// A target by md5 from memory, the search cache, or RocksDB, cached for later searches.
    fn target_sketch(&self, md5: &str) -> IndexResult<Option<ProteinSketch>> {
        if let Some(entry) = self.index.get_signatures().get(md5) {
            return Ok(Some(entry.value().clone()));
        }
        if let Some(entry) = self.sig_cache.get(md5) {
            return Ok(Some(entry.value().clone()));
        }
        let Some(target) = self.index.get_signature_by_md5(md5)? else { return Ok(None) };
        self.sig_cache.insert(md5.to_string(), target.clone());
        Ok(Some(target))
    }

    /// The r_database and K a search should use for `settings.scoring`, and where they
    /// came from, in order of preference: `explicit` (`--ka-k`, with `--ka-r-database` or
    /// else the closed-form lambda, r_database 1); a fit stored in the index for this
    /// scoring, whatever null it used, when this search counts Pr(same) by the rule the
    /// fit was made with (`stored_fits_apply`; under another rule the fit's K is not used,
    /// though `main` still takes its penalty and give-up margin); a fresh fit on
    /// `settings.n_queries` calibration queries if that is nonzero. Otherwise no K, with the
    /// reason in `KaSource::Unfitted`: the search still extends regions but prints no
    /// Karlin-Altschul E-value, because an E-value without a fit for its own index is not
    /// printed.
    ///
    /// The searcher keeps the count of places that K was fitted with and uses it in every
    /// `region_ka_evalue` until the next call, so pass the K on to `set_extension`. An
    /// `explicit` K comes with no count and is used with m n.
    pub fn resolve_ka(
        &mut self,
        explicit: Option<KaParams>,
        settings: KaCalibrationSettings,
    ) -> IndexResult<(Option<KaParams>, KaSource)> {
        self.ell_table = None;
        self.asked_area = settings.area;
        if let Some(params) = explicit {
            let source =
                if params.r_database == 1.0 { KaSource::Given } else { KaSource::GivenFit };
            return Ok((Some(params), source));
        }
        let stored = self.index.ka_calibration(settings.scoring)?;
        let stored_rule_differs = stored.is_some() && !self.stored_fits_apply();
        if let Some(stored) = stored.filter(|_| self.stored_fits_apply()) {
            let ell_table = self.index.ka_ell_table(&stored)?;
            if ell_table.is_some() && self.length_counts.is_none() {
                return Err(self.no_lengths_error(&stored));
            }
            self.ell_table = ell_table;
            return Ok((Some(stored.ka_params()), KaSource::Index(Box::new(stored))));
        }
        let ExtensionScoring { mismatch_penalty, xdrop } = settings.scoring;
        if settings.n_queries == 0 {
            let reason = if stored_rule_differs {
                format!(
                    "the index's fit for mismatch penalty {mismatch_penalty}, give-up margin \
                     {xdrop} was made with --pr-same-from {}, not {}, and --ka-queries 0 \
                     forbids fitting one now",
                    describe_index_rule(self.index_rule),
                    self.pr_same_scope
                )
            } else {
                format!(
                    "the index has none for mismatch penalty {mismatch_penalty}, give-up \
                     margin {xdrop}, and --ka-queries 0 forbids fitting one now"
                )
            };
            return Ok((None, KaSource::Unfitted(reason)));
        }
        if settings.area == KaArea::ScoreLength && self.length_counts.is_none() {
            // A fit made now would count m n without saying why.
            if let Some(stored) = self.index.ka_calibrations()?.first() {
                return Err(self.no_lengths_error(stored));
            }
        }
        let report = self.calibrate_ka(settings)?;
        self.ell_table = report.score_length.map(|score_length| score_length.ell);
        match report.fitted {
            Some(fit) => Ok((Some(fit.ka_params()), KaSource::Fitted(Box::new(fit)))),
            // decoy_from_target needs a stored raw sequence, so no queries at all means the
            // index has none to build them from, and more --ka-queries cannot help.
            // Extension needs the raw sequences too, so a search that went on would extend
            // nothing; stop here and say why.
            None if report.n_queries == 0 => Err(anyhow::anyhow!(
                "no Karlin-Altschul fit for mismatch penalty {mismatch_penalty}, give-up \
                 margin {xdrop}: the index stores no raw sequences to build calibration \
                 queries from, so no fit can be made on it. Pass --ka-k."
            )
            .into()),
            None => {
                let reason = format!(
                    "mismatch penalty {mismatch_penalty}, give-up margin {xdrop}: {} \
                     calibration queries gave {} regions, but fewer than {MIN_FIT_POINTS} score \
                     bins held {MIN_BIN_COUNT} regions each",
                    report.n_queries, report.n_regions,
                );
                Ok((None, KaSource::Unfitted(reason)))
            }
        }
    }

    /// How the K that `resolve_ka` returned with `source` counts the places where a region
    /// could start, for the search log. None when there is no K. On an index made by kmerseek
    /// 0.6.1 or earlier it gives the command for the count new indexes in its alphabet use,
    /// when that is another one.
    pub fn search_area_line(&self, source: &KaSource) -> IndexResult<Option<String>> {
        let line = match source {
            KaSource::Unfitted(_) => return Ok(None),
            KaSource::Given | KaSource::GivenFit => {
                "Search area: residues (--ka-k comes with no count of places, so m x n is used)"
            }
            _ if self.ell_table.is_some() => {
                "Search area: score-length (the places where a chance region of the same score \
                 fits)"
            }
            KaSource::Fitted(_) if self.asked_area == KaArea::ScoreLength => {
                "Search area: residues (the index counts score-length places, but the fit made \
                 now could not)"
            }
            KaSource::Fitted(_) => "Search area: residues (the fit made now counts m x n places)",
            KaSource::Index(fit) if self.index.stores_ka_area(fit)? => {
                "Search area: residues (the index's fit counts m x n places)"
            }
            KaSource::Index(fit) => {
                let line = "Search area: residues (the index does not say how its fit counts \
                            places, so it was made by kmerseek 0.6.1 or earlier: m x n)";
                return Ok(Some(match calibration_defaults(self.index.moltype()).area {
                    KaArea::Residues => line.to_string(),
                    KaArea::ScoreLength => format!(
                        "{line}. To count only the places where a chance region fits, run {}",
                        self.score_length_command(fit)
                    ),
                }));
            }
        };
        Ok(Some(line.to_string()))
    }

    /// Why an index with the `KaArea::ScoreLength` fit `stored` cannot count places, and what
    /// to run.
    fn no_lengths_error(&self, stored: &KaCalibration) -> IndexError {
        IndexError::CorruptIndex(format!(
            "the index at {} holds a score-length fit but no usable sequence lengths; to count \
             them again, run {}, or rebuild it with `kmerseek index`",
            self.index.path().display(),
            self.score_length_command(stored)
        ))
    }

    /// The command that makes `fit`, one of this index's, again with `KaArea::ScoreLength` and
    /// changes nothing else. It names every setting stored with the fit, because the new fit
    /// takes the old one's place and `kmerseek calibrate` uses its defaults for the rest. The
    /// number of reference shuffles is not stored, so the text says to repeat it.
    fn score_length_command(&self, fit: &KaCalibration) -> String {
        let reference = fit.reference.map_or(String::new(), |r| format!(" --ka-reference {r}"));
        let shuffles = fit.reference.map_or("", |_| {
            " (add --ka-reference-shuffles if the fit was made with more than 1: the index does \
             not store it)"
        });
        format!(
            "`kmerseek calibrate --target {} --extend-mismatch-penalty {} --extend-xdrop {} \
             --ka-queries {} --ka-seed {} --ka-null {}{reference} --ka-area score-length`{shuffles}",
            shell_quoted(&self.index.path().display().to_string()),
            fit.scoring.mismatch_penalty,
            fit.scoring.xdrop,
            fit.n_queries,
            fit.seed,
            fit.null,
        )
    }

    /// Make sure the index stores its sequence lengths, which a `KaArea::ScoreLength` fit
    /// needs. One made by kmerseek 0.6.1 or earlier has none: they are counted on every stored
    /// sequence and stored, which needs the index open read-write.
    pub fn ensure_sequence_lengths(&mut self) -> IndexResult<()> {
        if self.length_counts.is_none() {
            self.index.count_and_store_length_counts()?;
            self.length_counts = self.index.sequence_length_counts();
        }
        Ok(())
    }

    /// Create a searcher over an index built in this process.
    ///
    /// Finalizes the index so its k-mer-to-protein index is on disk, then reads the search
    /// structures back exactly as `load` would for a saved index. Sketches the index
    /// holds in memory (from `store_signatures` or `load`) are used directly; the rest
    /// are read on demand.
    pub fn new(index: ProteomeIndex) -> IndexResult<Self> {
        index.finalize()?;
        let cache = index.load_search_cache()?.ok_or(IndexError::NoSavedState)?;
        Self::from_cache(index, cache)
    }

    /// Load a searcher from a saved index.
    ///
    /// Opens the database without loading any signatures into memory. Signatures are
    /// loaded on demand during search via `get_signature_by_md5()`.
    pub fn load<P: AsRef<Path>>(path: P) -> IndexResult<Self> {
        let index = ProteomeIndex::open_for_search(&path)?;
        let cache = index.load_search_cache()?.ok_or(IndexError::NoSavedState)?;
        let (targets, kmers) = (cache.target_list.len(), cache.kmer_protein_index.len());
        eprintln!("Loaded search cache: {targets} targets, {kmers} k-mers indexed");
        Self::from_cache(index, cache)
    }

    fn from_cache(index: ProteomeIndex, cache: SearchCache) -> IndexResult<Self> {
        let kmer_protein_index = Arc::new(cache.kmer_protein_index);
        let db_n_kmers = kmer_protein_index.n_kmer_protein_pairs();
        let db_n_residues = index.total_residues() as f64;
        let stats = SearchStats {
            total_signatures: cache.target_list.len(),
            kmer_protein_index: kmer_protein_index.clone(),
        };
        let database_classes = stored_database_classes(&index);
        let length_counts = index.sequence_length_counts();
        let index_rule = index.pr_same_rule()?;
        // An index whose rule is region-database but which holds no usable composition
        // starts on the default rule, `RegionLengthScaled`, with its stored fits not in use
        // (`stored_fits_apply` is false); `set_pr_same_scope(RegionDatabase)` then says what
        // to run. Loading still works, so `kmerseek search --pr-same-from region` can read
        // such an index. So does an index whose rule this version does not know: it starts
        // on the default too.
        let pr_same_scope = match (index_rule, &database_classes) {
            (Some(PrSameScope::RegionDatabase), None) | (None, _) => PrSameScope::default(),
            (Some(rule), _) => rule,
        };
        Ok(Self {
            index,
            stats,
            target_n_hashes: OnceLock::new(),
            target_list: cache.target_list,
            sig_cache: DashMap::new(),
            query_kmer_frequencies: None,
            total_queries: 0,
            db_n_kmers,
            db_n_residues,
            length_counts,
            ell_table: None,
            asked_area: KaArea::Residues,
            extension: None,
            pr_same_scope,
            database_classes,
            index_rule,
            seg_mask: false,
        })
    }

    /// `result` again under every other entry name stored with its target's sequence. Those
    /// entries have the same sequence, so every statistic, region and residue is the same;
    /// only the name differs.
    fn alias_results(&self, result: &SearchResult) -> Vec<SearchResult> {
        let names = self.index.alias_names(&result.target_md5);
        names
            .iter()
            .map(|name| {
                let mut copy = result.clone();
                copy.target_name.clone_from(name);
                for region in &mut copy.matched_regions {
                    region.target_name.clone_from(name);
                }
                copy
            })
            .collect()
    }

    /// Prepare a query for efficient batch searching
    ///
    /// WHY: This method pre-computes expensive operations (extracting mins as HashSet, calculating
    /// TF-IDF) that would otherwise be repeated for each target comparison. By doing this once
    /// per query, we improve performance for batch searches (1 query vs many targets). This follows
    /// the idiomatic Rust pattern of preparing data once and reusing it, rather than recomputing
    /// it repeatedly.
    ///
    /// # Arguments
    /// * `query` - The query sketch to prepare
    ///
    /// # Returns
    /// A `PreparedQuery` struct containing pre-computed query data
    pub fn prepare_query<'a>(&self, query: &'a ProteinSketch) -> PreparedQuery<'a> {
        PreparedQuery {
            sketch: query,
            mins: query.mins_as_set(),
            n_kmers: n_kmers(
                query,
                &multi_reading_windows(query),
                query.signature().minhash.mins().iter(),
            ),
            tfidf: self.calculate_tfidf(query),
            position_prefix: self.build_position_prefix(query),
            composition: class_sequence(query).map(class_composition),
            seg_masked: if self.seg_mask {
                query.get_raw_sequence().map(masked_prefix)
            } else {
                None
            },
            db_frequency: self.query_db_frequency(query),
            total_signatures: self.stats.total_signatures,
            places: match self.ell_table {
                Some(_) => std::iter::repeat_with(OnceLock::new).take(CACHED_PLACES_BINS).collect(),
                None => Vec::new(),
            },
        }
    }

    /// The database frequency of each query k-mer the database holds (see
    /// `PreparedQuery::db_frequency`).
    fn query_db_frequency(&self, query: &ProteinSketch) -> HashMap<u64, usize> {
        let mins = query.signature().minhash.mins();
        mins.into_iter().filter_map(|h| Some((h, self.stats.kmer_frequency(h)?))).collect()
    }

    /// Builds the per-position frequency prefix sums consumed by `region_expectation`. Runs
    /// once per query in `prepare_query`, not once per region per target: `search_one` calls
    /// `compare` once per candidate target sharing the query, and each `compare` call sums
    /// the expectation over every matched region, so without this the query's full k-mer set
    /// would be rescanned target-count x region-count times instead of once.
    fn build_position_prefix(&self, query: &ProteinSketch) -> Vec<f64> {
        let total_signatures = self.stats.total_signatures as f64;
        Self::build_prefix(query, |hashval| {
            self.stats.kmer_frequency(hashval).unwrap_or(1) as f64 / total_signatures
        })
    }

    /// The IDF of every k-mer window the query and target share, keyed by (query position,
    /// target position). Where both hold an ambiguous residue in the window and share
    /// several of its readings, the window keeps the smallest IDF, so it counts once and
    /// never as rarer than the most common reading the two proteins share.
    fn shared_window_idf(
        query: &PreparedQuery<'_>,
        target: &ProteinSketch,
        intersection: &HashSet<u64>,
    ) -> HashMap<(usize, usize), f64> {
        let mut window_idf: HashMap<(usize, usize), f64> = HashMap::new();
        for (qpos, tpos, hashval) in shared_position_pairs(query.sketch, target, intersection) {
            let idf = query.idf(hashval).unwrap_or(0.0);
            window_idf.entry((qpos, tpos)).and_modify(|v| *v = v.min(idf)).or_insert(idf);
        }
        window_idf
    }

    /// Lays `per_hash(h)` out by k-mer start position and returns its prefix sums, so any
    /// window `[a, b)` of positions sums to `prefix[b] - prefix[a]`.
    ///
    /// A position holding an ambiguous residue (B, J or Z) is recorded under every reading's
    /// hash, so a position can carry several hashes. Their values are added, which keeps the
    /// whole-query total equal to the sum `calculate_expected_shared_kmers` takes over every
    /// query hash for a target of mean size.
    ///
    /// Sized to the highest k-mer start position actually present in `query.kmer_positions()`,
    /// not to the raw sequence length, since raw sequences are only optionally stored.
    fn build_prefix(query: &ProteinSketch, per_hash: impl Fn(u64) -> f64) -> Vec<f64> {
        let n_positions = query
            .kmer_positions()
            .values()
            .flat_map(|positions| positions.iter().copied())
            .max()
            .map_or(0, |max_pos| max_pos + 1);

        let mut position_value = vec![0.0; n_positions];
        for (&hashval, positions) in query.kmer_positions() {
            let value = per_hash(hashval);
            for &p in positions {
                position_value[p] += value;
            }
        }

        let mut prefix = Vec::with_capacity(n_positions + 1);
        prefix.push(0.0);
        let mut running = 0.0;
        for value in position_value {
            running += value;
            prefix.push(running);
        }
        prefix
    }

    /// Comprehensive search method that calculates all metrics including TF-IDF and overlap probability
    ///
    /// This is the single, idiomatic search method that replaces search_single, search_multiple,
    /// and search_with_kmer_extraction. It performs parallel processing for multiple queries
    /// and calculates all similarity metrics in one pass for efficiency.
    ///
    /// # Arguments
    /// * `queries` - Slice of query signatures to search against the database
    /// * `filters` - Result-level filters applied while searching; failing results are never
    ///   allocated into the returned `Vec` (see `SearchFilters`)
    ///
    /// # Returns
    /// Vector of SearchResult containing all similarity metrics, in `sort_results` order
    #[must_use = "search results should be used to process query matches"]
    pub fn search(
        &self,
        queries: &[ProteinSketch],
        filters: &SearchFilters,
    ) -> Result<Vec<SearchResult>> {
        // Create progress bar for tracking query processing
        let progress = ProgressBar::new(queries.len() as u64);
        progress.set_style(
            ProgressStyle::with_template(
                "{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} queries ({percent}%) | ETA: {eta}",
            )
            .unwrap()
            .progress_chars("=>-"),
        );
        progress.set_message("Searching...");

        let total_queries = queries.len();

        // Perform parallel search across all queries using the k-mer-to-protein index
        let all_results: Vec<SearchResult> = queries
            .par_iter()
            .flat_map(|query| {
                // search_one uses the k-mer-to-protein index to find candidates
                let results = self.search_one(query, filters, total_queries);

                // Update progress after processing each query
                progress.inc(1);

                results
            })
            .collect();

        progress.finish_with_message("Search complete");

        let mut sorted_results = all_results;
        sort_results(&mut sorted_results);

        Ok(sorted_results)
    }

    /// Every candidate target compared with `prepared`, in parallel and in no set order:
    /// the work of `search_one` before its results are collected and sorted.
    ///
    /// The candidates are `candidate_targets`: targets that share k-mers with the query,
    /// looked up in the posting files and filtered by `filters` before any target is read.
    /// Results that fail `filters` are never built. Each stored sequence gives at most one
    /// result; `search_one` adds the copies for repeated entry names. Returning the iterator rather than a
    /// `Vec` lets a caller that needs only part of each result, as the Karlin-Altschul fit
    /// needs only region scores, use each one and drop it, instead of holding every
    /// region of every target at once.
    fn candidate_results<'s>(
        &'s self,
        prepared: &'s PreparedQuery<'s>,
        filters: &'s SearchFilters,
        total_queries: usize,
    ) -> impl ParallelIterator<Item = SearchResult> + 's {
        let candidates = {
            let _timer = Timer::start(Step::CandidateLookup);
            self.candidate_targets(prepared, filters)
        };

        // Three paths for signature access (checked in order of cost):
        //   1. In-memory DashMap (populated in slow path for old DBs): zero-copy O(1) lookup
        //   2. sig_cache (DashMap populated on demand): avoids repeated RocksDB reads for hot targets
        //   3. On-demand RocksDB loading: first access per target; result stored in sig_cache
        let sigs = self.index.get_signatures();
        candidates.into_par_iter().filter_map(move |idx| {
            let md5 = &self.target_list[idx as usize];

            // Path 1: in-memory signatures (slow path for old DBs without search cache)
            if let Some(entry) = sigs.get(md5.as_str()) {
                return self.compare(prepared, entry.value(), filters, total_queries);
            }

            // Path 2: sig_cache hit (target was loaded by an earlier query)
            if let Some(entry) = self.sig_cache.get(md5.as_str()) {
                return self.compare(prepared, entry.value(), filters, total_queries);
            }

            // Path 3: first-time load from RocksDB; store in cache for future queries
            let target = {
                let _timer = Timer::start(Step::SignatureLoad);
                self.index.get_signature_by_md5(md5).ok()??
            };
            let result = self.compare(prepared, &target, filters, total_queries);
            self.sig_cache.insert(md5.clone(), target);
            result
        })
    }

    /// Search a single query against all targets in the index
    ///
    /// WHY: This enables streaming search where queries are processed one at a time
    /// without accumulating all query signatures in memory. This is critical for
    /// large-scale searches (e.g., 159k human proteins) where loading all queries
    /// into memory would require 50+ GB.
    ///
    /// Uses the k-mer-to-protein index to find candidate targets (those sharing ≥1 k-mer
    /// with the query) before doing full pairwise comparison. This skips the vast majority
    /// of targets with no k-mer overlap, reducing work from O(all_targets) to O(candidates).
    ///
    /// `filters` is applied inline as each candidate is compared: results that fail are never
    /// pushed into the returned `Vec`, rather than being built up and filtered out afterward.
    ///
    /// A hit on a sequence stored under several entry names is reported under each name.
    pub fn search_one(
        &self,
        query: &ProteinSketch,
        filters: &SearchFilters,
        total_queries: usize,
    ) -> Vec<SearchResult> {
        let mut results = self.search_stored(query, filters, total_queries);
        let copies: Vec<SearchResult> =
            results.iter().flat_map(|r| self.alias_results(r)).collect();
        results.extend(copies);
        sort_results(&mut results);
        results
    }

    /// `search_one` with one result per stored sequence: a sequence held by several entries
    /// is reported once, under the name it was first indexed with.
    fn search_stored(
        &self,
        query: &ProteinSketch,
        filters: &SearchFilters,
        total_queries: usize,
    ) -> Vec<SearchResult> {
        let prepared = {
            let _timer = Timer::start(Step::PrepareQuery);
            self.prepare_query(query)
        };
        let mut results: Vec<SearchResult> =
            self.candidate_results(&prepared, filters, total_queries).collect();
        let _timer = Timer::start(Step::SortResults);
        sort_results(&mut results);
        results
    }

    /// Targets that can pass `filters`, found from the k-mer-to-protein index alone.
    ///
    /// Each query k-mer's protein ID list adds one to every target it names. A protein ID list
    /// names a target once, so a target's count is exactly how many k-mers it shares with
    /// the query: the `n_intersecting_hashes` that `compare` checks against
    /// `min_shared_kmers` and the containment threshold. Applying those checks here drops
    /// the same targets `compare` would, before their signatures are read from disk.
    /// With `max_kmer_targets` set, a target must also share at least one k-mer whose
    /// protein ID list is no longer than that.
    /// How many k-mer hashes each target's sketch holds, by target index.
    fn target_n_hashes(&self) -> &[u32] {
        self.target_n_hashes.get_or_init(|| {
            count_target_hashes(&self.stats.kmer_protein_index, self.target_list.len())
        })
    }

    fn candidate_targets(&self, query: &PreparedQuery<'_>, filters: &SearchFilters) -> Vec<u32> {
        let max_targets = filters.max_kmer_targets.unwrap_or(usize::MAX);
        // Per target: shared k-mers, and whether one of them is not common.
        let mut counts: HashMap<u32, (usize, bool)> = HashMap::new();
        for kmer in &query.mins {
            let Some(targets) = self.stats.kmer_protein_index.get(*kmer) else { continue };
            let rare = targets.len() <= max_targets;
            for &idx in targets {
                let entry = counts.entry(idx).or_insert((0, false));
                entry.0 += 1;
                entry.1 |= rare;
            }
        }
        let n_kmers = query.n_kmers as f64;
        let mut chance =
            filters.max_shared_kmer_pvalue.map(|p| ChanceMinimum::new(self, query.sketch, p));
        counts
            .into_iter()
            .filter(|&(idx, (shared, rare))| {
                rare && shared >= filters.min_shared_kmers
                    && shared as f64 / n_kmers >= filters.threshold
                    && chance
                        .as_mut()
                        .is_none_or(|c| c.passes(shared, self.target_n_hashes()[idx as usize]))
            })
            .map(|(idx, _)| idx)
            .collect()
    }

    /// Perform all-vs-all search without cloning signatures
    ///
    /// WHY: This method is optimized for all-vs-all searches where query and target are the same
    /// database. Instead of cloning all signatures (which is expensive for large databases), this
    /// method works directly with references from the index. We collect only the MD5 keys (cheap
    /// String clones) and parallelize over those, looking up the actual signatures in the DashMap.
    /// This avoids cloning the large ProteinSketch objects while still enabling parallel processing.
    /// `compare()` skips every target with the query's sequence, so a protein is never paired
    /// with itself, nor with another entry name stored under the same sequence.
    ///
    /// `filters` is forwarded to `search_one`, so failing results are never allocated into the
    /// returned `Vec` (see `SearchFilters`).
    ///
    /// # Returns
    /// Vector of SearchResult containing all similarity metrics, in `sort_results` order
    #[must_use = "search results should be used to process query matches"]
    pub fn search_all_vs_all(&self, filters: &SearchFilters) -> Result<Vec<SearchResult>> {
        // Collect all signatures as owned ProteinSketch values to use as queries.
        // Two paths: in-memory DashMap (slow path / old DBs) or on-demand RocksDB (fast path).
        let all_queries: Vec<ProteinSketch> = {
            let sigs = self.index.get_signatures();
            if !sigs.is_empty() {
                sigs.iter().map(|entry| entry.value().clone()).collect()
            } else {
                // Fast path: load all signatures from RocksDB via target_list
                self.target_list
                    .iter()
                    .filter_map(|md5| {
                        // Check sig_cache first, then RocksDB
                        if let Some(entry) = self.sig_cache.get(md5.as_str()) {
                            return Some(entry.value().clone());
                        }
                        let sig = self.index.get_signature_by_md5(md5).ok()??;
                        self.sig_cache.insert(md5.clone(), sig.clone());
                        Some(sig)
                    })
                    .collect()
            }
        };

        // Create progress bar for tracking query processing
        let progress = ProgressBar::new(all_queries.len() as u64);
        progress.set_style(
            ProgressStyle::with_template(
                "{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} queries ({percent}%) | ETA: {eta}",
            )
            .unwrap()
            .progress_chars("=>-"),
        );
        progress.set_message("Searching all-vs-all...");

        let total_queries = all_queries.len();

        // Use search_one (k-mer-to-protein index) for each query instead of exhaustive O(N²)
        // iteration
        let all_results: Vec<SearchResult> = all_queries
            .par_iter()
            .flat_map(|query| {
                let results = self.search_one(query, filters, total_queries);
                progress.inc(1);
                results
            })
            .collect();

        progress.finish_with_message("Search complete");

        let mut sorted_results = all_results;
        sort_results(&mut sorted_results);

        Ok(sorted_results)
    }

    /// Calculate comprehensive similarity between query and target signatures including TF-IDF and overlap probability
    ///
    /// This method uses the standalone `calculate_similarity` function for the core calculation,
    /// then adds database-specific metrics (TF-IDF and overlap probability) that require the
    /// database context.
    ///
    /// # Why PreparedQuery?
    ///
    /// The `PreparedQuery` struct encapsulates all query-specific data that needs to be computed
    /// once per query and reused across many target comparisons. This avoids redundant allocations
    /// and calculations when comparing the same query against many targets. The standalone
    /// `calculate_similarity` function extracts this data itself, which is fine for 1v1 comparisons
    /// but less efficient for batch operations.
    ///
    /// # Performance Considerations
    ///
    /// For batch searches (1 query vs many targets), this method is more efficient than calling
    /// `calculate_similarity` directly because:
    /// 1. `query.mins` is extracted once and reused
    /// 2. `query.tfidf` is calculated once per query and reused
    /// 3. Database-specific metrics (overlap probability) are calculated using pre-computed stats
    ///
    /// For 1v1 comparisons or testing, use `calculate_similarity` directly.
    pub(crate) fn compare(
        &self,
        query: &PreparedQuery<'_>,
        target: &ProteinSketch,
        filters: &SearchFilters,
        total_queries: usize,
    ) -> Option<SearchResult> {
        // A target with the query's key has the query's own sequence, so it is skipped in
        // every search, not only all-vs-all: its hit says nothing new, and keeping it would
        // add one row per query that is in the database.
        if query.sketch.signature().md5sum == target.signature().md5sum {
            return None;
        }

        let intersection_timer = Timer::start(Step::Intersection);
        // Use pre-computed query.mins from PreparedQuery and compute target mins once.
        // WHY: query.mins is already a HashSet built in prepare_query(). Using it directly
        // avoids recomputing the query HashSet on every comparison. target_mins is computed
        // once here and reused for intersection and calculate_similarity_from_precomputed,
        // avoiding a second target HashSet allocation inside calculate_similarity.
        let target_mins = target.mins_as_set();
        let intersection: HashSet<u64> = query.mins.intersection(&target_mins).cloned().collect();

        // Skip if no intersection
        if intersection.is_empty() {
            return None;
        }

        // Containment and n_intersecting_hashes are cheap - just the intersection size - so
        // check them before the expensive per-pair work below (find_matched_regions walks both
        // sequences; abundance_stats sorts the intersection). Candidates failing these never
        // pay for that work.
        //
        // The E-value check cannot be hoisted up here: a region's E-value isn't known until
        // the regions exist and are scored, so pairs that fail it pay for region-finding
        // before being rejected.
        //
        // Shared hashes over the query's k-mers is an upper bound on containment (a window
        // matched under two readings counts once in the real figure, see `n_kmers`), so
        // rejecting on it here is safe; the exact value is checked again once the result
        // exists.
        let n_intersecting_hashes = intersection.len();
        let containment_bound = n_intersecting_hashes as f64 / query.n_kmers as f64;
        if containment_bound < filters.threshold || n_intersecting_hashes < filters.min_shared_kmers
        {
            return None;
        }

        let query_expected_shared_kmers =
            self.expected_shared_kmers_with(query.sketch, target_mins.len(), |h| {
                query.kmer_frequency(h)
            });

        // Floating-point addition is not associative, so summing in HashSet order changes the
        // last digit from run to run. Every per-hash sum below walks this sorted copy instead.
        let mut shared_hashes: Vec<u64> = intersection.iter().copied().collect();
        shared_hashes.sort_unstable();

        // Calculate database-specific overlap metrics
        let mean_matched_kmer_freq = Self::calculate_mean_matched_kmer_freq(query, &shared_hashes);
        let sum_matched_kmer_freq = Self::calculate_sum_matched_kmer_freq(query, &shared_hashes);

        drop(intersection_timer);

        // Build the similarity result using the pre-computed intersection and mins sets
        let regions_timer = Timer::start(Step::MatchedRegions);
        let mut result = calculate_similarity_from_precomputed(
            query.sketch,
            &query.mins,
            target,
            &target_mins,
            &intersection,
        )?;
        drop(regions_timer);
        if result.containment < filters.threshold {
            return None;
        }

        let query_enrichment =
            fold_enrichment(n_intersecting_hashes as u32, query_expected_shared_kmers);

        // SEG costs one pass over the target per pair, next to the walk over both sequences
        // that built the regions.
        if let (Some(q_masked), Some(t_raw)) = (&query.seg_masked, target.get_raw_sequence()) {
            result.matched_regions = drop_masked_seeds(
                std::mem::take(&mut result.matched_regions),
                q_masked,
                &masked_prefix(t_raw),
                query.sketch,
                target,
            );
        }

        if let Some(params) = self.extension {
            let _timer = Timer::start(Step::Extension);
            result.matched_regions = extend_regions(
                std::mem::take(&mut result.matched_regions),
                query.sketch,
                target,
                params,
            );
        }

        // Each matched region's own expected chance count of shared k-mers, enrichment and IDF
        // sums, so a tight local match is not diluted by the whole protein's k-mer count.
        let scoring_timer = Timer::start(Step::RegionScoring);
        let ksize = query.sketch.protein_ksize() as usize;
        // Listing the shared windows costs (query copies × target copies) per repeated
        // k-mer, so skip it when there is no region to score.
        let window_idf = if result.matched_regions.is_empty() {
            HashMap::new()
        } else {
            Self::shared_window_idf(query, target, &intersection)
        };
        for region in result.matched_regions.iter_mut() {
            // lambda: for each query k-mer positioned inside this region, how many target
            // signatures contain that k-mer's hash, divided by the total number of target
            // signatures, summed. See region_expectation for the exact formula.
            let lambda =
                region_expectation(&query.position_prefix, region.start, region.end, ksize);
            // find_matched_regions never emits a region shorter than ksize or with no
            // shared k-mer in it, and extension only grows a region. debug_assert catches
            // either loudly if that invariant is ever broken.
            debug_assert!(
                region.length >= ksize as u32 && region.n_shared >= 1,
                "bad region: length={}, n_shared={}, ksize={ksize}",
                region.length,
                region.n_shared
            );
            let n_shared = region.n_shared;
            region.expected_shared_kmers = lambda;
            region.enrichment = fold_enrichment(n_shared, lambda);
            // How rare the k-mers that make up this region are, in total and on average: one
            // IDF per shared window, over the same windows as lambda.
            region.tfidf = region_shared_idf(&window_idf, region, ksize);
            region.mean_idf = region.tfidf / n_shared as f64;
        }

        drop(scoring_timer);
        let classes = pair_classes(query, target);
        measure_runs(&mut result.matched_regions, query.sketch, target);
        self.set_pr_same(&mut result.matched_regions, query.sketch, target, classes.as_ref());
        // Query length for both E-values, in the positions matches are counted on.
        let m = class_length(query.sketch);

        // Karlin-Altschul bits and E-value per region, on its own pr_same (`set_pr_same`).
        // Only meaningful with a mismatch penalty, which is the score's mismatch term.
        // No K (no fit for this index): the regions stay extended and unscored here.
        if let Some(params) = self.extension {
            let _timer = Timer::start(Step::KarlinAltschul);
            if let (Some(q_enc), Some(t_enc), Some(classes), Some(ka)) =
                (class_sequence(query.sketch), class_sequence(target), &classes, params.ka)
            {
                let lambda = |pr_same: f64| {
                    karlin_altschul_lambda(pr_same, params.scoring.mismatch_penalty) * ka.r_database
                };
                // The whole pair's lambda: chaining is tried only when it is positive, and a
                // chained region with no pr_same of its own falls back to it. Under
                // `RegionDatabase` the background both sides are drawn from is the
                // database's composition, so the pair-level Pr(same) is the database's. Under
                // `Pair` it is the value every region gets; under `RegionScaled` it is
                // what an ordinary region gets; under `Region` an ordinary region gets a
                // little more (`region_pr_same_scaled`), so the gate is slightly looser
                // than the regions it lets through. Under `RegionLengthScaled` an ordinary
                // region also gets more, between the two, and nearer `Region`'s value the
                // more agreeing positions it has (`region_pr_same_length_scaled`), so the
                // gate is looser than those regions as well.
                let pair_pr_same = match (self.pr_same_scope, &self.database_classes) {
                    (PrSameScope::RegionDatabase, Some(database)) => database.pr_same,
                    _ => classes.pr_same,
                };
                let ka_lambda = lambda(pair_pr_same);
                self.score_extended(&mut result.matched_regions, query, params.scoring, ka);
                if params.chain_max_gap > 0 && ka_lambda > 0.0 && ka.k > 0.0 {
                    let moltype = query.sketch.moltype().to_string();
                    let pair = ChainContext {
                        q: q_enc,
                        t: t_enc,
                        q_raw: query.sketch.get_raw_sequence(),
                        t_raw: target.get_raw_sequence(),
                        moltype: &moltype,
                        params,
                        k: ka.k,
                        r_database: ka.r_database,
                        ka_lambda,
                        m,
                        n_t: t_enc.len() as f64,
                        n_targets: self.stats.total_signatures as f64,
                    };
                    result.matched_regions =
                        chain_regions(std::mem::take(&mut result.matched_regions), &pair);
                }
            }
        }

        // A chain's span holds positions none of its members did; count its pr_same again.
        if result.matched_regions.iter().any(|r| r.n_chained > 1) {
            self.set_pr_same(&mut result.matched_regions, query.sketch, target, classes.as_ref());
        }
        self.score_runs(&mut result.matched_regions, m);

        // The pair stands or falls on its strongest written region: the lowest E-value.
        // `chain_regions` keeps a chain only when it is no worse than its strongest member, so
        // turning chaining on never drops a pair.
        let best_evalue =
            result.matched_regions.iter().filter_map(|region| region.evalue).min_by(f64::total_cmp);
        if !filters.evalue_passes(best_evalue) {
            return None;
        }

        // Timed only for a kept result, as the doc on `Step::ResultMetrics` says.
        let _metrics_timer = Timer::start(Step::ResultMetrics);

        // Fill in database-specific metrics
        // joint_kmer_freq = Σ freq_query[h] * freq_target[h] for h in intersection.
        // Only computed in two-pass mode (when set_query_frequencies() has been called).
        let joint_kmer_freq = if let Some(qfreqs) = &self.query_kmer_frequencies {
            let total_q = self.total_queries as f64;
            let total_t = self.stats.total_signatures as f64;
            shared_hashes
                .iter()
                .map(|&h| {
                    let fq = qfreqs.get(&h).copied().unwrap_or(0) as f64 / total_q;
                    let ft = query.kmer_frequency(h).unwrap_or(0) as f64 / total_t;
                    fq * ft
                })
                .sum()
        } else {
            0.0
        };

        result.query_tfidf = query.tfidf;
        result.coverage_score = Self::calculate_coverage_score(query, &shared_hashes, target);
        result.mean_matched_kmer_freq = mean_matched_kmer_freq;
        result.sum_matched_kmer_freq = sum_matched_kmer_freq;
        result.query_expected_shared_kmers = query_expected_shared_kmers;
        result.query_enrichment = query_enrichment;
        result.joint_kmer_freq = joint_kmer_freq;
        result.db_n_targets = self.stats.total_signatures;
        result.db_n_kmers = self.db_n_kmers;
        result.run_n_queries = total_queries;
        result.pr_same_from = self.pr_same_scope;

        Some(result)
    }

    /// Fill `ka_bits` and `ka_evalue` on every region whose own `pr_same` gives a positive
    /// lambda, with places counted the way `ka` was fitted (`ell_table`).
    fn score_extended(
        &self,
        regions: &mut [MatchedRegion],
        query: &PreparedQuery<'_>,
        scoring: ExtensionScoring,
        ka: KaParams,
    ) {
        let (m, n) = (class_length(query.sketch), self.db_n_residues);
        let penalty = scoring.mismatch_penalty;
        for region in regions.iter_mut() {
            let matches = region.length as f64 - region.n_mismatches as f64;
            let raw = matches - penalty * region.n_mismatches as f64;
            let closed_form = region.pr_same.map_or(0.0, |p| karlin_altschul_lambda(p, penalty));
            let lambda = closed_form * ka.r_database;
            let has_evalue = lambda > 0.0 && ka.k > 0.0; // false for a NaN too
            if !has_evalue {
                continue;
            }
            region.ka_bits = ka.bits(lambda, raw);
            region.ka_evalue = Some(match &self.ell_table {
                None => ka.evalue(lambda, raw, m, n),
                // The bins `ell` was read from hold x without r_database.
                Some(ell) => {
                    ka.evalue_in_places(lambda, raw, self.places(query, ell, closed_form * raw))
                }
            });
        }
    }

    /// Places where a chance region of normalised score `x` = lambda S could start between
    /// `query` and the database, at the mean length `ell` gives for that score.
    fn places(&self, query: &PreparedQuery<'_>, ell: &EllTable, x: f64) -> f64 {
        let bin = score_bin(x);
        let count = || {
            // INVARIANT: `resolve_ka` sets `ell_table` only when the lengths are known.
            let length_counts = self.length_counts.as_deref().expect("lengths with ell_table");
            search_area(class_length(query.sketch), length_counts, ell.ell(bin))
        };
        match usize::try_from(bin).ok().and_then(|bin| query.places.get(bin)) {
            Some(kept) => *kept.get_or_init(count),
            None => count(),
        }
    }

    /// Set `pr_same` on every region of one pair, by `self.pr_same_scope`. With any of the
    /// four region scopes (all but `Pair`) a region outside either stored sequence gets
    /// None, as `measure_runs` gives it no run length.
    fn set_pr_same(
        &self,
        regions: &mut [MatchedRegion],
        query: &ProteinSketch,
        target: &ProteinSketch,
        classes: Option<&PairClasses>,
    ) {
        let (Some(classes), Some(q), Some(t)) =
            (classes, class_sequence(query), class_sequence(target))
        else {
            regions.iter_mut().for_each(|r| r.pr_same = None);
            return;
        };
        for region in regions.iter_mut() {
            region.pr_same = match self.pr_same_scope {
                PrSameScope::Pair => Some(classes.pr_same),
                PrSameScope::Region => region_pr_same(q, t, region, classes),
                PrSameScope::RegionScaled => region_pr_same_scaled(q, t, region, classes),
                PrSameScope::RegionLengthScaled => {
                    region_pr_same_length_scaled(q, t, region, classes)
                }
                PrSameScope::RegionDatabase => self
                    .database_classes
                    .as_ref()
                    .and_then(|database| region_pr_same(q, t, region, database)),
            };
        }
    }

    /// Fill `run_evalue`, and the `evalue` chosen from it and `ka_evalue`, on every region
    /// of one pair, from the `pr_same` that `set_pr_same` gave each.
    fn score_runs(&self, regions: &mut [MatchedRegion], m: f64) {
        let n_targets = self.stats.total_signatures as f64;
        for region in regions.iter_mut() {
            // The run E-value once, then its mid-p and step-factor versions from it.
            let run = region
                .pr_same
                .filter(|_| region.run_length > 0)
                .map(|p| (p, run_evalue(p, region.run_length, m, self.db_n_residues, n_targets)));
            region.run_evalue = run.map(|(_, e)| e);
            region.run_evalue_midp = run.map(|(p, e)| run_evalue_midp(e, p));
            region.choose_evalue(run.map(|(p, e)| run_evalue_step(e, p)));
        }
    }

    /// Set query-proteome k-mer frequencies for two-pass joint_kmer_freq computation.
    ///
    /// Call this after loading the searcher and before the search loop.
    /// `freqs` maps each k-mer hash to the number of query sequences containing it.
    /// `total` is the total number of query sequences processed.
    pub fn set_query_frequencies(&mut self, freqs: HashMap<u64, usize>, total: usize) {
        self.query_kmer_frequencies = Some(freqs);
        self.total_queries = total;
    }

    /// Calculate TF-IDF score for a query signature
    #[must_use = "TF-IDF score should be used to rank search results"]
    pub fn calculate_tfidf(&self, query: &ProteinSketch) -> f64 {
        let query_mins = query.signature().minhash.mins();
        let mut tfidf_sum = 0.0;

        for min in query_mins {
            if let Some(idf) = self.stats.idf(min) {
                // TF is the abundance of the k-mer in the query (simplified to 1 if no abundance tracking)
                let tf = 1.0; // Could be enhanced to use actual abundance if available
                tfidf_sum += tf * idf;
            }
        }

        tfidf_sum
    }

    /// Mean frequency of matched k-mers in the target database: mean(freq_target[h]/N) over intersection.
    /// Higher values = matched k-mers are more common in the target DB (less discriminative).
    /// Range: [0, 1]. Pass the hashes sorted so the sum is the same on every run.
    pub fn calculate_mean_matched_kmer_freq(
        query: &PreparedQuery<'_>,
        intersection: &[u64],
    ) -> f64 {
        if intersection.is_empty() {
            return 0.0;
        }

        // Calculate average frequency of intersecting k-mers in the database
        // Sequential iter: intersections are typically small (< 200 elements); rayon
        // thread-pool overhead dominates for small collections.
        let sum_freq: f64 = intersection
            .iter()
            .map(|&hashval| {
                // Get frequency of this k-mer in the database (how many signatures contain it)
                let db_frequency = query.kmer_frequency(hashval).unwrap_or(1) as f64;
                let total_signatures = query.total_signatures as f64;

                // Normalize frequency to [0,1] range
                db_frequency / total_signatures
            })
            .sum();

        // Return average instead of sum
        sum_freq / intersection.len() as f64
    }

    /// Sum of target-DB frequencies for matched k-mers: Σ freq_target[h]/N over intersection.
    /// Takes the pre-computed intersection set directly.
    /// Higher = matched k-mers are collectively more common in the target DB.
    /// Folddisco's coverage score: `sum of IDF over the shared k-mers * L^-alpha`, with
    /// `alpha = COVERAGE_LENGTH_EXPONENT` and L the target length in residues. See
    /// `SearchResult::coverage_score`. A hash the database has never seen contributes 0,
    /// matching `calculate_tfidf`.
    fn calculate_coverage_score(
        query: &PreparedQuery<'_>,
        intersection: &[u64],
        target: &ProteinSketch,
    ) -> f64 {
        let Some(target_length) = target.get_raw_sequence().map(str::len) else {
            return 0.0;
        };
        let idf_sum: f64 =
            intersection.iter().map(|hashval| query.idf(*hashval).unwrap_or(0.0)).sum();
        idf_sum * (target_length as f64).powf(-COVERAGE_LENGTH_EXPONENT)
    }

    fn calculate_sum_matched_kmer_freq(query: &PreparedQuery<'_>, intersection: &[u64]) -> f64 {
        let total_signatures = query.total_signatures as f64;
        intersection
            .iter()
            .map(|&hashval| {
                let db_frequency = query.kmer_frequency(hashval).unwrap_or(1) as f64;
                db_frequency / total_signatures
            })
            .sum()
    }

    /// Sum of target-DB frequencies for matched k-mers, computed from two sketches directly.
    /// Equivalent to `calculate_sum_matched_kmer_freq` but takes sketches instead of a pre-computed
    /// intersection (useful when no intersection HashSet is available).
    pub fn calculate_sum_matched_kmer_freq_from_sketches(
        &self,
        query_sketch: &ProteinSketch,
        target_sketch: &ProteinSketch,
    ) -> f64 {
        let query_mins = query_sketch.signature().minhash.mins();
        let target_mins = target_sketch.mins_as_set();
        let total_signatures = self.stats.total_signatures as f64;

        // Sum database frequencies only for k-mers that actually match (sequential iter)
        query_mins
            .iter()
            .filter(|&&hashval| target_mins.contains(&hashval))
            .map(|&hashval| {
                let db_frequency = self.stats.kmer_frequency(hashval).unwrap_or(1) as f64;
                db_frequency / total_signatures
            })
            .sum()
    }

    /// Expected number of k-mers the query shares by chance with a target holding
    /// `target_n_hashes` k-mers.
    ///
    /// ```text
    /// f(h) = freq_target(h) / N             share of database proteins holding h
    /// r    = target_n_hashes / mean_hashes  target size relative to the mean protein
    /// μ    = Σ over query k-mers h of  1 - (1 - f(h))^r   the Poisson mean, not an E-value
    /// ```
    ///
    /// `mean_hashes` is `db_n_kmers / N`: the sum of freq_target over every hash counts each
    /// (protein, k-mer) pair once, so it is the database's total k-mers per protein. A
    /// protein of mean size has r = 1 and μ = Σ f(h). A longer target holds more k-mers and
    /// so shares more with any query by chance. Without r, titin (TTN, 35_991 residues, with
    /// r = 48.6 at hp_lehninger2 k=17) ranked first by fold enrichment and by p-value among the
    /// human proteins hit by Ced-9 and by P66. The power, rather than
    /// f(h) * r, keeps each term a probability when f(h) * r would pass 1.
    ///
    /// 0.0 when the database or the target is empty, which `poisson_survival` reads as no
    /// evidence. The target check is needed, not only tidy: a k-mer in every protein has
    /// f(h) = 1, and at r = 0 its term is 0 * ln(0) = NaN.
    pub fn calculate_expected_shared_kmers(
        &self,
        query_sketch: &ProteinSketch,
        target_n_hashes: usize,
    ) -> f64 {
        self.expected_shared_kmers_with(query_sketch, target_n_hashes, |h| {
            self.stats.kmer_frequency(h)
        })
    }

    /// `calculate_expected_shared_kmers` with each k-mer's database frequency read from
    /// `frequency`, so `compare` can use the query's own table instead of the k-mer-to-protein index files.
    fn expected_shared_kmers_with(
        &self,
        query_sketch: &ProteinSketch,
        target_n_hashes: usize,
        frequency: impl Fn(u64) -> Option<usize>,
    ) -> f64 {
        let total_signatures = self.stats.total_signatures as f64;
        if total_signatures == 0.0 || self.db_n_kmers == 0 || target_n_hashes == 0 {
            return 0.0;
        }
        let mean_hashes = self.db_n_kmers as f64 / total_signatures;
        // Sequential iter: rayon overhead is unjustified for per-query-sized collections.
        let shares = query_sketch
            .signature()
            .minhash
            .mins()
            .into_iter()
            .map(|hashval| frequency(hashval).unwrap_or(1) as f64 / total_signatures);
        expected_shared_kmers(shares, target_n_hashes as f64 / mean_hashes)
    }

    /// Get the underlying index
    pub fn index(&self) -> &ProteomeIndex {
        &self.index
    }

    /// Get search statistics
    pub fn stats(&self) -> &SearchStats {
        &self.stats
    }
}

/// Start positions of the windows of `sketch` sketched under more than one hash: the
/// windows holding a residue the alphabet keeps ambiguous (see `disambiguate_kmer`).
fn multi_reading_windows(sketch: &ProteinSketch) -> HashSet<usize> {
    let mut hashes_at: HashMap<usize, usize> = HashMap::new();
    for positions in sketch.kmer_positions().values() {
        // Almost every hash sits at one position. A repeated k-mer holds several, and an
        // index written before readings were merged after encoding holds the same position
        // 2^n times, hence the dedup.
        if let [position] = positions.as_slice() {
            *hashes_at.entry(*position).or_default() += 1;
            continue;
        }
        let mut positions = positions.clone();
        positions.sort_unstable();
        positions.dedup();
        for position in positions {
            *hashes_at.entry(position).or_default() += 1;
        }
    }
    hashes_at.into_iter().filter(|&(_, n)| n > 1).map(|(position, _)| position).collect()
}

/// How many k-mers the hashes in `hashes` stand for in `sketch`. A hash counts once, except
/// in a window sketched under several readings (`multi_reading_windows`), where the window
/// counts once however many of its readings are in `hashes`.
///
/// A window holding n residues the alphabet keeps ambiguous is sketched under 2^n hashes,
/// and a true homolog matches one of them. Counting hashes would count the other readings
/// as misses: topi ribonuclease (P00659) holds 541 hashes for 115 windows at k=10, so
/// against goat ribonuclease, which matches 105 of its windows, its containment could never
/// pass 115/541. Counting hashes on the matched side fails the other way, since a copy of the
/// same protein matches all 541. So containment and jaccard count with this on both sides.
/// For a sketch with no ambiguous residue it is the hash count, so those sketches keep the
/// containment and jaccard sourmash reports.
fn n_kmers<'a>(
    sketch: &ProteinSketch,
    multi_reading: &HashSet<usize>,
    hashes: impl Iterator<Item = &'a u64>,
) -> usize {
    let mut windows: HashSet<usize> = HashSet::new();
    let mut single_reading = 0;
    for hash in hashes {
        let mut in_multi_reading_window = false;
        for position in sketch.kmer_positions().get(hash).into_iter().flatten() {
            if multi_reading.contains(position) {
                windows.insert(*position);
                in_multi_reading_window = true;
            }
        }
        if !in_multi_reading_window {
            single_reading += 1;
        }
    }
    single_reading + windows.len()
}

/// Inner implementation: calculate similarity given pre-computed mins sets and intersection.
///
/// WHY: Called from both `calculate_similarity` (which computes the HashSets itself) and
/// `ProteinSearcher::compare` (which has already computed them for candidate pre-filtering).
/// Sharing one implementation prevents the intersection and size calculations from being
/// redundantly repeated across the call stack.
fn calculate_similarity_from_precomputed(
    query: &ProteinSketch,
    query_mins: &HashSet<u64>,
    target: &ProteinSketch,
    target_mins: &HashSet<u64>,
    intersection: &HashSet<u64>,
) -> Option<SearchResult> {
    let n_intersecting_hashes = intersection.len();
    if n_intersecting_hashes == 0 {
        return None;
    }

    // The readings of one window count once on both sides of every fraction (see `n_kmers`).
    // Jaccard takes the smaller of the two shared counts, so it reads the same from either
    // side and a sketch against a copy of itself scores 1.
    let query_multi = multi_reading_windows(query);
    let target_multi = multi_reading_windows(target);
    let query_size = n_kmers(query, &query_multi, query_mins.iter());
    let target_size = n_kmers(target, &target_multi, target_mins.iter());
    let shared_in_query = n_kmers(query, &query_multi, intersection.iter());
    let shared_in_target = n_kmers(target, &target_multi, intersection.iter());
    let shared = shared_in_query.min(shared_in_target);
    let union_size = query_size + target_size - shared;

    let containment = shared_in_query as f64 / query_size as f64;
    let jaccard = shared as f64 / union_size as f64;
    let containment_target_in_query = shared_in_target as f64 / target_size as f64;
    let max_containment = containment.max(containment_target_in_query);

    let query_abunds = query.signature().minhash.abunds();
    let target_abunds = target.signature().minhash.abunds();

    let (average_abund, median_abund, std_abund) = if let (Some(qa), Some(ta)) =
        (query_abunds.as_ref(), target_abunds.as_ref())
    {
        let query_mins_sorted = query.signature().minhash.mins();
        let target_mins_sorted = target.signature().minhash.mins();
        significance::abundance_stats(intersection, &query_mins_sorted, qa, &target_mins_sorted, ta)
    } else {
        (1.0, 1.0, 0.0)
    };

    let f_weighted_target_in_query = significance::weighted_fraction_target_in_query(
        query_abunds.as_deref(),
        target_abunds.as_deref(),
    );

    let matched_regions = find_matched_regions(query, target, intersection);

    // Number of distinct positions a region could have started at in this query. Regions are
    // chosen after the fact (the best-looking gapless run is kept), so a per-region score
    // needs to be corrected by how many candidate positions it was chosen from. This is that
    // count.
    //
    // saturating_sub guards seq.len() - ksize from underflowing (both are usize; a plain `-`
    // would panic in debug and wrap to a huge number in release) if seq is ever shorter than
    // ksize. In practice that cannot happen here: this function already returned above when
    // the intersection is empty, and a non-empty intersection means the query produced at
    // least one k-mer, which means seq.len() >= ksize. The saturating form is a defensive
    // floor for that invariant, not a case this code path exercises.
    let region_search_space = query
        .get_raw_sequence()
        .map(|seq| seq.len().saturating_sub(query.protein_ksize() as usize) + 1)
        .unwrap_or(0);

    Some(SearchResult {
        query_name: query.signature().name.clone(),
        query_md5: query.signature().md5sum.clone(),
        target_name: target.signature().name.clone(),
        target_md5: target.signature().md5sum.clone(),
        containment,
        n_intersecting_hashes,
        ksize: query.protein_ksize(),
        scaled: query.signature().minhash.scaled(),
        moltype: query.moltype().to_string(),
        jaccard,
        max_containment,
        average_abund,
        median_abund,
        std_abund,
        containment_target_in_query,
        f_weighted_target_in_query,
        query_tfidf: 0.0,                 // requires database context
        coverage_score: 0.0,              // requires database context
        mean_matched_kmer_freq: 0.0,      // requires database context
        sum_matched_kmer_freq: 0.0,       // requires database context
        query_expected_shared_kmers: 0.0, // requires database context
        query_enrichment: 0.0,            // requires database context
        joint_kmer_freq: 0.0,             // requires two-pass query frequencies
        region_search_space,
        db_n_targets: 0,                      // requires database context
        db_n_kmers: 0,                        // requires database context
        run_n_queries: 0,                     // requires a search run
        pr_same_from: PrSameScope::default(), // set by the searcher, with db_n_targets
        matched_regions,
    })
}

/// Calculate similarity between two protein sketches without requiring database context.
///
/// This is a standalone function for 1v1 comparisons that calculates all basic similarity
/// metrics (containment, jaccard, abundance statistics, matched regions) without needing
/// a `ProteinSearcher` instance. For database-specific metrics (TF-IDF, overlap probability),
/// use `ProteinSearcher::compare` instead.
///
/// # Why Standalone?
///
/// This function doesn't require any state from `ProteinSearcher`. It only operates on the
/// sketches provided, making it easier to test and more reusable. This follows idiomatic Rust:
/// functions that don't need state should be standalone. The pattern matches `find_matched_regions`.
///
/// # Arguments
/// * `query` - Query protein sketch
/// * `target` - Target protein sketch to compare against
///
/// # Returns
/// `Some(SearchResult)` if there's any intersection between the sketches, `None` otherwise.
/// TF-IDF is set to 0.0 and overlap probability is set to 1.0, as these metrics require
/// database context and are meaningless for 1v1 comparisons.
///
/// # Example
/// ```
/// use kmerseek::sketch::ProteinSketch;
/// use kmerseek::search::calculate_similarity;
///
/// let query = ProteinSketch::from_protein_sequence("query", "ATCGATCG", 10, 1, "hp_lehninger2").unwrap();
/// let target = ProteinSketch::from_protein_sequence("target", "ATCGATCG", 10, 1, "hp_lehninger2").unwrap();
/// let result = calculate_similarity(&query, &target);
/// ```
#[must_use]
pub fn calculate_similarity(query: &ProteinSketch, target: &ProteinSketch) -> Option<SearchResult> {
    let query_mins = query.mins_as_set();
    let target_mins = target.mins_as_set();
    let intersection: HashSet<u64> = query_mins.intersection(&target_mins).cloned().collect();
    calculate_similarity_from_precomputed(query, &query_mins, target, &target_mins, &intersection)
}

/// Every (query position, target position, hash) triple where a shared k-mer starts, one per
/// pairing of a hash's query starts with its target starts. Unsorted.
fn shared_position_pairs(
    query_sketch: &ProteinSketch,
    target_sketch: &ProteinSketch,
    intersection: &HashSet<u64>,
) -> Vec<(usize, usize, u64)> {
    // Build mapping from hashval to positions for both query and target
    // WHY: We need to maintain correspondence between query and target positions for each
    // k-mer hash. This allows us to find the correct target region for each query region.
    let mut hashval_to_query_positions: HashMap<u64, Vec<usize>> = HashMap::new();
    let mut hashval_to_target_positions: HashMap<u64, Vec<usize>> = HashMap::new();

    for &hashval in intersection {
        if let (Some(query_poss_raw), Some(target_poss_raw)) = (
            query_sketch.kmer_positions().get(&hashval),
            target_sketch.kmer_positions().get(&hashval),
        ) {
            let mut query_poss = query_poss_raw.clone();
            query_poss.sort();
            query_poss.dedup();
            hashval_to_query_positions.insert(hashval, query_poss);

            let mut target_poss = target_poss_raw.clone();
            target_poss.sort();
            target_poss.dedup();
            hashval_to_target_positions.insert(hashval, target_poss);
        }
    }

    // Build (query_pos, target_pos) pairs for each hashval using the maps built above.
    let mut query_target_pairs: Vec<(usize, usize, u64)> = Vec::new();
    for (&hashval, query_poss) in &hashval_to_query_positions {
        if let Some(target_poss) = hashval_to_target_positions.get(&hashval) {
            for &qpos in query_poss {
                for &tpos in target_poss {
                    query_target_pairs.push((qpos, tpos, hashval));
                }
            }
        }
    }
    query_target_pairs
}

/// Whether two stored encoded residues agree under `moltype`: the same class, or an
/// ambiguous letter on either side that can encode to the other side's class. A protein20
/// sketch stores no encoded sequence, so its raw residues are compared, and there an
/// ambiguous letter agrees with either residue it stands for.
fn residues_agree(moltype: &str) -> impl Fn(u8, u8) -> bool {
    let encode = residue_encoder(moltype);
    move |query, target| encoded_residues_agree(query, target, &encode)
}

/// Whether two stored encoded regions of equal length agree residue by residue.
fn encoded_regions_agree(query: &str, target: &str, agree: &impl Fn(u8, u8) -> bool) -> bool {
    query.len() == target.len() && query.bytes().zip(target.bytes()).all(|(q, t)| agree(q, t))
}

/// The maximal stretch of agreeing encoded residues on one diagonal through the seed k-mer
/// at (`qpos`, `tpos`), as `[start, end)` in query coordinates. `None` when the seed window
/// itself disagrees, which can only be a hash collision now that an ambiguous residue
/// agrees with either class it stands for.
fn exact_run_around(
    query: &[u8],
    target: &[u8],
    qpos: usize,
    tpos: usize,
    ksize: usize,
    residues_agree: &impl Fn(u8, u8) -> bool,
) -> Option<(usize, usize)> {
    let offset = tpos as isize - qpos as isize;
    let agree = |i: usize| {
        let j = i as isize + offset;
        i < query.len()
            && j >= 0
            && (j as usize) < target.len()
            && residues_agree(query[i], target[j as usize])
    };
    if !(qpos..qpos + ksize).all(agree) {
        return None;
    }
    let mut start = qpos;
    while start > 0 && agree(start - 1) {
        start -= 1;
    }
    let mut end = qpos + ksize;
    while agree(end) {
        end += 1;
    }
    Some((start, end))
}

/// Region detection when the sketches keep only a `1/scaled` sample of their k-mers.
///
/// With every k-mer present, `find_matched_regions` reads a region straight off the shared
/// k-mers: consecutive shared starts on one diagonal are an exact match, and its length is
/// the count plus `ksize - 1`. A sampled sketch keeps k-mers by hash value, so the shared
/// starts on a diagonal sit about `scaled` apart and are rarely adjacent. That rule would
/// turn every match into a scatter of single k-mers.
///
/// Here each shared k-mer is a seed instead. The sequences are stored, so the seed's diagonal
/// is walked outward while the residues agree, which recovers the full exact match the seed
/// sits in, including the k-mers the sample dropped. A seed inside a run already emitted is
/// skipped. Every region returned is therefore a maximal exact match of at least `ksize`
/// residues holding at least one sampled shared k-mer.
///
/// That is the dense path's set minus any match the sample missed entirely, with one
/// difference: the walk compares residues, while the dense path chains sketched k-mers. A
/// window the sketch never held (one rejected by `disambiguate_kmer`, or dropped as low
/// complexity) breaks a dense run but not a walk, so a run through such a window is reported
/// here as one region where the dense path reports two.
///
/// `n_shared` counts only the sampled k-mers inside the run, since those are the observations the
/// region's expected chance count of shared k-mers is summed over.
///
/// The walk uses the encoded sequence, falling back to the raw one when no encoded copy is
/// stored (the full alphabet encodes to itself, so `protein20` sketches keep only the raw
/// sequence). `moltype_seq` is empty in that case, as on the dense path. Returns nothing
/// when either sketch stores no sequence at all, since the walk needs one.
fn find_sampled_regions(
    query_sketch: &ProteinSketch,
    target_sketch: &ProteinSketch,
    intersection: &HashSet<u64>,
) -> Vec<MatchedRegion> {
    let ksize = query_sketch.protein_ksize() as usize;
    let (Some(query_raw), Some(target_raw)) =
        (query_sketch.get_raw_sequence(), target_sketch.get_raw_sequence())
    else {
        return Vec::new();
    };
    let has_encoded = query_sketch.get_moltype_sequence().is_some();
    let query_encoded = query_sketch.get_moltype_sequence().unwrap_or(query_raw);
    let target_encoded = target_sketch.get_moltype_sequence().unwrap_or(target_raw);
    let query_name = query_sketch.signature().name.clone();
    let target_name = target_sketch.signature().name.clone();
    let moltype = query_sketch.moltype().clone();
    let agree = residues_agree(&moltype.to_string());

    // Seeds grouped by diagonal (target start minus query start), sorted within each.
    let mut seeds_by_diagonal: BTreeMap<isize, Vec<usize>> = BTreeMap::new();
    for (qpos, tpos, _) in shared_position_pairs(query_sketch, target_sketch, intersection) {
        seeds_by_diagonal.entry(tpos as isize - qpos as isize).or_default().push(qpos);
    }

    let mut regions = Vec::new();
    for (diagonal, mut seeds) in seeds_by_diagonal {
        seeds.sort_unstable();
        seeds.dedup();
        // Query positions below this start inside a run already emitted on this diagonal.
        let mut covered_until = 0;
        for (i, &qpos) in seeds.iter().enumerate() {
            if qpos < covered_until {
                continue;
            }
            let tpos = (qpos as isize + diagonal) as usize;
            let Some((start, end)) = exact_run_around(
                query_encoded.as_bytes(),
                target_encoded.as_bytes(),
                qpos,
                tpos,
                ksize,
                &agree,
            ) else {
                continue;
            };
            let last_start = end - ksize;
            let n_shared = seeds[i..].iter().take_while(|&&p| p <= last_start).count();
            covered_until = last_start + 1;

            let target_start = (start as isize + diagonal) as usize;
            let target_end = target_start + (end - start);
            regions.push(MatchedRegion {
                start: start as u32,
                end: end as u32,
                subseq: query_raw[start..end].to_string(),
                target_start: target_start as u32,
                target_end: target_end as u32,
                target_subseq: target_raw[target_start..target_end].to_string(),
                moltype_seq: if has_encoded {
                    target_encoded[target_start..target_end].to_string()
                } else {
                    String::new()
                },
                length: (end - start) as u32,
                n_shared: n_shared as u32,
                ..MatchedRegion::unscored(&query_name, &target_name, &moltype)
            });
        }
    }
    regions.sort_by_key(|r| r.start);
    regions
}

/// Find all consecutive matched regions of k-mer overlap between a query and target sequences
///
/// WHY: This is a standalone function because it doesn't require any state from ProteinSearcher.
/// It only operates on the sketches and intersection provided. This makes it easier to test and
/// more reusable. This is idiomatic Rust - functions that don't need state should be standalone.
///
/// # Panics
///
/// If the two sketches differ in k-mer size, alphabet, or scaled factor. Sketches built by
/// `search` share all three with the index; `--query-is-index` checks them before searching.
#[must_use = "matched regions should be used to analyze query-target alignments"]
pub fn find_matched_regions(
    query_sketch: &ProteinSketch,
    target_sketch: &ProteinSketch,
    intersection: &HashSet<u64>,
) -> Vec<MatchedRegion> {
    // Ensure that query and target protein sketches are the same ksize
    assert_eq!(query_sketch.protein_ksize(), target_sketch.protein_ksize());
    let ksize = query_sketch.protein_ksize() as usize;
    let query_name = query_sketch.signature().name.clone();
    let target_name = target_sketch.signature().name.clone();

    // Ensure that both query and target have the same moltypes
    assert_eq!(query_sketch.moltype(), target_sketch.moltype());
    let moltype = query_sketch.moltype().clone();
    let agree = residues_agree(&moltype.to_string());

    // A sampled sketch has too few adjacent shared k-mers for the consecutive-position rule
    // below; see find_sampled_regions.
    assert_eq!(query_sketch.scaled(), target_sketch.scaled());
    if query_sketch.scaled() > 1 {
        return find_sampled_regions(query_sketch, target_sketch, intersection);
    }

    let mut query_target_pairs = shared_position_pairs(query_sketch, target_sketch, intersection);

    if query_target_pairs.is_empty() {
        return Vec::new();
    }

    // Sort by diagonal (target position minus query position), then by query position, so
    // the walk below only ever compares neighbours on one diagonal. Sorting by query
    // position alone interleaved diagonals whenever a k-mer occurs more than once in the
    // target: pairs (q, t1), (q, t2), (q+1, t1+1) put (q, t2) between the two that continue
    // a run, the consecutive check failed, and one exact match came out as several regions
    // (BCL-2 against its own sequence at hp k=12 reported 144 residues, not 239).
    let diagonal = |p: &(usize, usize, u64)| p.1 as isize - p.0 as isize;
    query_target_pairs.sort_by(|a, b| diagonal(a).cmp(&diagonal(b)).then_with(|| a.0.cmp(&b.0)));
    // A position whose ambiguous residue gives two readings appears once per reading, so
    // duplicate positions are dropped.
    query_target_pairs.dedup_by_key(|&mut (q, t, _)| (q, t));

    // Find all consecutive regions where both query and target positions are consecutive
    let mut consecutive_regions = Vec::new();
    let mut i: usize = 0;

    while i < query_target_pairs.len() {
        let (query_start_pos, target_start_pos, _) = query_target_pairs[i];
        let mut consecutive_count: usize = 1;
        let mut j: usize = i + 1;

        // Find consecutive pairs where both query and target positions increment by 1
        // WHY: We need both query and target to be consecutive to form a valid matched region.
        // This ensures we match the correct target region to each query region.
        while j < query_target_pairs.len() {
            let (prev_qpos, prev_tpos, _) = query_target_pairs[j - 1];
            let (curr_qpos, curr_tpos, _) = query_target_pairs[j];

            // Check if both query and target positions are consecutive
            if curr_qpos == prev_qpos + 1 && curr_tpos == prev_tpos + 1 {
                consecutive_count += 1;
                j += 1;
            } else {
                break;
            }
        }

        // Calculate end positions
        let query_end_pos = query_start_pos + consecutive_count + ksize - 1;
        let target_end_pos = target_start_pos + consecutive_count + ksize - 1;

        // Get sequences for extraction
        // WHY: We handle missing sequences gracefully instead of panicking. If sequences aren't
        // stored (because store_raw_sequences was false), we can't extract matched regions, so
        // we return an empty vector. This ensures consistency with the index configuration.
        let (query_raw_sequence, target_raw_sequence) =
            match (query_sketch.get_raw_sequence(), target_sketch.get_raw_sequence()) {
                (Some(q), Some(t)) => (q, t),
                _ => {
                    // Sequences not available - return empty regions
                    // WHY: This can happen when store_raw_sequences is false. Instead of panicking,
                    // we return empty regions, which is the correct behavior when sequences aren't stored.
                    return Vec::new();
                }
            };

        // Extract subsequences using correct positions
        // WHY: Query subsequence uses query positions, target subsequence uses target positions.
        // This is the fix for the bug where both were using query positions.
        // We add bounds checking to prevent panics from out-of-bounds slicing.
        if query_end_pos > query_raw_sequence.len() || target_end_pos > target_raw_sequence.len() {
            // Bounds check failed - skip this region
            i = j;
            continue;
        }
        let query_subseq = &query_raw_sequence[query_start_pos..query_end_pos];
        let target_subseq = &target_raw_sequence[target_start_pos..target_end_pos];

        // Get moltype sequences for validation
        // WHY: We handle missing encoded sequences gracefully. If they're not available,
        // we skip validation but still extract the regions. This ensures consistency with
        // the index configuration where sequences might not be stored.
        let (target_moltype_sequence, query_moltype_sequence) =
            match (target_sketch.get_moltype_sequence(), query_sketch.get_moltype_sequence()) {
                (Some(t), Some(q)) => (t, q),
                _ => {
                    // Encoded sequences not available - skip validation but still extract regions
                    // WHY: This can happen when store_raw_sequences is false. We can still extract
                    // regions from raw sequences, but we skip the moltype validation step.
                    // We reuse the already-extracted subsequences to avoid duplicate bounds checking.
                    // Note: query_subseq and target_subseq are already defined above, so we use them directly.

                    // No encoded sequence stored, so `moltype_seq` stays empty.
                    consecutive_regions.push(MatchedRegion {
                        start: query_start_pos as u32,
                        end: query_end_pos as u32,
                        subseq: query_subseq.to_string(),
                        target_start: target_start_pos as u32,
                        target_end: target_end_pos as u32,
                        target_subseq: target_subseq.to_string(),
                        length: (query_end_pos - query_start_pos) as u32,
                        n_shared: consecutive_count as u32,
                        ..MatchedRegion::unscored(&query_name, &target_name, &moltype)
                    });

                    i = j;
                    continue;
                }
            };

        // Extract moltype subsequences using correct positions
        // WHY: We add bounds checking to prevent panics from out-of-bounds slicing.
        if query_end_pos > query_moltype_sequence.len()
            || target_end_pos > target_moltype_sequence.len()
        {
            // Bounds check failed - skip this region
            i = j;
            continue;
        }
        let query_moltype_seq = &query_moltype_sequence[query_start_pos..query_end_pos];
        let target_moltype_seq = &target_moltype_sequence[target_start_pos..target_end_pos];

        // The two encoded regions must agree residue by residue, with an ambiguous letter
        // agreeing with either class it stands for. They share the same k-mers, so a
        // disagreement can only be a hash collision.
        if !encoded_regions_agree(query_moltype_seq, target_moltype_seq, &agree) {
            i = j;
            continue;
        }

        consecutive_regions.push(MatchedRegion {
            start: query_start_pos as u32,
            end: query_end_pos as u32,
            subseq: query_subseq.to_string(),
            target_start: target_start_pos as u32,
            target_end: target_end_pos as u32,
            target_subseq: target_subseq.to_string(),
            moltype_seq: target_moltype_seq.to_string(),
            length: (query_end_pos - query_start_pos) as u32,
            n_shared: consecutive_count as u32,
            ..MatchedRegion::unscored(&query_name, &target_name, &moltype)
        });

        i = j;
    }

    // Sort regions by query position (earliest first)
    // WHY: Regions are already in position order from the loop, but we sort explicitly to ensure
    // correctness and make the ordering clear. Sorting by position makes it easier to understand
    // the sequence of matches along the query sequence.
    //
    // NOTE: We do NOT filter out overlapping regions because query positions may overlap while
    // target positions differ. For example, a 12-mer match at query 170:182 and target 81:93 is
    // distinct from a 19-mer match at query 162:181 and target 138:157, even though the query
    // positions overlap. All matches are reported because they represent different alignments.
    consecutive_regions.sort_by_key(|a| a.start);

    consecutive_regions
}

/// Walk one direction from a seed edge along the encoded sequences until the give-up
/// margin ends it.
///
/// `positions` yields (query index, target index) pairs stepping away from the seed. Returns
/// how many positions the best-scoring extension covers. The score starts at 0 on the seed
/// edge, so a side whose score never rises above 0 keeps nothing, however far the walk went
/// before giving up. `extend_regions` calls this once per side; `docs/images/xdrop_walk_bcl2_ced9_bh1.png`
/// shows both walks on one seed. `agree` is `residues_agree`, so an ambiguous residue scores
/// +1 against either class it stands for, as it did when the seed k-mers were hashed.
fn xdrop_walk(
    q: &[u8],
    t: &[u8],
    positions: impl Iterator<Item = (usize, usize)>,
    params: ExtensionParams,
    agree: &impl Fn(u8, u8) -> bool,
) -> usize {
    let mut score = 0.0;
    let mut best = 0.0;
    let mut best_len = 0;
    for (n, (qi, ti)) in positions.enumerate() {
        score += if agree(q[qi], t[ti]) { 1.0 } else { -params.scoring.mismatch_penalty };
        if score > best {
            best = score;
            best_len = n + 1;
        } else if best - score > params.scoring.xdrop {
            break;
        }
    }
    best_len
}

/// Grow each exact-run region outward with mismatches allowed, then merge regions on one
/// diagonal whose extended spans touch. See `ExtensionParams` for the why.
///
/// `n_shared` is carried from the seeds (summed on merge) and never recomputed from the
/// extended length, so it and the expected count still count shared k-mers, not residues.
/// `n_mismatches` is recounted over the final span, with an ambiguous residue agreeing with
/// either class it stands for. Regions come back sorted by query start.
///
/// Both sketches must carry a class sequence (`class_sequence`: the encoded sequence, or the
/// raw residues for `protein20`, which stores no encoded one) and a raw sequence; without
/// them the regions are returned unchanged, which is also what `find_matched_regions` does
/// in that case.
pub fn extend_regions(
    regions: Vec<MatchedRegion>,
    query_sketch: &ProteinSketch,
    target_sketch: &ProteinSketch,
    params: ExtensionParams,
) -> Vec<MatchedRegion> {
    if regions.is_empty() || params.scoring.mismatch_penalty <= 0.0 {
        return regions;
    }
    let (Some(q), Some(t), Some(q_raw), Some(t_raw)) = (
        class_sequence(query_sketch),
        class_sequence(target_sketch),
        query_sketch.get_raw_sequence(),
        target_sketch.get_raw_sequence(),
    ) else {
        return regions;
    };
    // `moltype_seq` holds the stored encoded sequence and stays empty when there is none,
    // as `find_matched_regions` leaves it.
    let t_enc = target_sketch.get_moltype_sequence();
    let agree = residues_agree(&query_sketch.moltype().to_string());

    // Extend every seed on its own diagonal.
    let mut extended: Vec<MatchedRegion> = regions
        .into_iter()
        .map(|mut r| {
            let (qs, qe) = (r.start as usize, r.end as usize);
            let (ts, te) = (r.target_start as usize, r.target_end as usize);
            let right = xdrop_walk(q, t, (qe..q.len()).zip(te..t.len()), params, &agree);
            let left = xdrop_walk(q, t, (0..qs).rev().zip((0..ts).rev()), params, &agree);
            r.start = (qs - left) as u32;
            r.end = (qe + right) as u32;
            r.target_start = (ts - left) as u32;
            r.target_end = (te + right) as u32;
            r
        })
        .collect();

    // Merge on (diagonal, start): two seeds whose extensions meet are one match.
    let diagonal = |r: &MatchedRegion| r.target_start as i64 - r.start as i64;
    extended.sort_by_key(|r| (diagonal(r), r.start));
    let mut merged: Vec<MatchedRegion> = Vec::with_capacity(extended.len());
    for r in extended {
        if let Some(last) = merged.last_mut() {
            if diagonal(last) == diagonal(&r) && r.start <= last.end {
                // The union of the two spans. Both walks past the later seed see the same
                // residues from the same score, so in practice the ends already agree.
                last.end = last.end.max(r.end);
                last.target_end = last.target_end.max(r.target_end);
                last.n_shared += r.n_shared;
                continue;
            }
        }
        merged.push(r);
    }

    // Rebuild the derived fields over the final spans.
    for r in merged.iter_mut() {
        let (qs, qe) = (r.start as usize, r.end as usize);
        let (ts, te) = (r.target_start as usize, r.target_end as usize);
        r.length = (qe - qs) as u32;
        r.n_mismatches =
            q[qs..qe].iter().zip(&t[ts..te]).filter(|&(&a, &b)| !agree(a, b)).count() as u32;
        r.subseq = q_raw[qs..qe].to_string();
        r.target_subseq = t_raw[ts..te].to_string();
        r.moltype_seq = t_enc.map_or(String::new(), |t| t[ts..te].to_string());
    }
    merged.sort_by_key(|r| r.start);
    merged
}

/// Prefix counts of SEG-masked residues (`seg::seg_mask`): entry i is how many of the first
/// i residues are masked, so a window's masked count is two lookups.
fn masked_prefix(residues: &str) -> Vec<u32> {
    let mut prefix = Vec::with_capacity(residues.len() + 1);
    prefix.push(0);
    let mut total = 0;
    for masked in seg::seg_mask(residues.as_bytes()) {
        total += u32::from(masked);
        prefix.push(total);
    }
    prefix
}

/// Drop every shared k-mer that touches a SEG-masked residue on either side, and split each
/// exact region where it loses one: what is left is the regions that seeding on the masked
/// sequences would have found. `q_masked` and `t_masked` are `masked_prefix` counts.
///
/// An exact region is `n_shared` consecutive shared k-mers on one diagonal, k-mer j
/// starting at (start + j, target_start + j). The regions must come from
/// `find_matched_regions` at scaled 1 and not yet be extended; a region that does not fit
/// that shape, or lies outside the sequences, is kept as it is.
fn drop_masked_seeds(
    regions: Vec<MatchedRegion>,
    q_masked: &[u32],
    t_masked: &[u32],
    query: &ProteinSketch,
    target: &ProteinSketch,
) -> Vec<MatchedRegion> {
    let (Some(q_raw), Some(t_raw)) = (query.get_raw_sequence(), target.get_raw_sequence()) else {
        return regions;
    };
    let t_enc = target.get_moltype_sequence();
    let k = query.protein_ksize() as usize;
    let masked = |prefix: &[u32], start: usize| prefix[start + k] > prefix[start];
    let mut out = Vec::with_capacity(regions.len());
    for region in regions {
        let (qs, ts, n) = (region.start as usize, region.target_start as usize, region.n_shared);
        let exact = region.length == n + k as u32 - 1;
        if !exact
            || region.end as usize >= q_masked.len()
            || region.target_end as usize >= t_masked.len()
        {
            out.push(region);
            continue;
        }
        let kept = |j: usize| !masked(q_masked, qs + j) && !masked(t_masked, ts + j);
        let mut j = 0;
        while j < n as usize {
            if !kept(j) {
                j += 1;
                continue;
            }
            let first = j;
            while j < n as usize && kept(j) {
                j += 1;
            }
            let (start, end) = (qs + first, qs + j - 1 + k);
            let (t_start, t_end) = (ts + first, ts + j - 1 + k);
            let mut piece = region.clone();
            piece.start = start as u32;
            piece.end = end as u32;
            piece.target_start = t_start as u32;
            piece.target_end = t_end as u32;
            piece.length = (end - start) as u32;
            piece.n_shared = (j - first) as u32;
            piece.subseq = q_raw[start..end].to_string();
            piece.target_subseq = t_raw[t_start..t_end].to_string();
            if !piece.moltype_seq.is_empty() {
                piece.moltype_seq = t_enc.map_or(String::new(), |t| t[t_start..t_end].to_string());
            }
            out.push(piece);
        }
    }
    out
}

/// The pair `chain_regions` works on: its sequences, the extension settings, and the
/// numbers the sum statistic needs, built once per pair in `ProteinSearcher::compare`.
pub struct ChainContext<'a> {
    /// The query's sequence that matches are counted on (`class_sequence`): the encoded
    /// sequence, or the raw residues for `protein20`.
    pub q: &'a [u8],
    /// The target's sequence that matches are counted on, as for `q`.
    pub t: &'a [u8],
    /// The query's raw residues, for the chain's `subseq`. None leaves regions unchained.
    pub q_raw: Option<&'a str>,
    /// The target's raw residues, for the chain's `target_subseq`.
    pub t_raw: Option<&'a str>,
    /// The alphabet `q` and `t` are encoded in, so a chain's recount lets an ambiguous
    /// residue agree with either class it stands for, as the seeds did.
    pub moltype: &'a str,
    /// Mismatch penalty and the chaining caps.
    pub params: ExtensionParams,
    /// Karlin-Altschul K; a chain is only formed when there is one.
    pub k: f64,
    /// The fit's r_database, the factor on each member's closed-form lambda.
    pub r_database: f64,
    /// This pair's lambda from the whole proteins, r_database applied: the lambda of a
    /// member that carries no `pr_same` of its own.
    pub ka_lambda: f64,
    /// Query length in residues, m.
    pub m: f64,
    /// Target length in residues, n_t.
    pub n_t: f64,
    /// Number of targets in the database, N: the sum P-value times N is the chain's
    /// E-value.
    pub n_targets: f64,
}

/// Chain colinear extended regions within `chain_max_gap` residues of each other on the
/// query and `chain_max_shift` diagonals apart into one region, scored with
/// Karlin-Altschul sum statistics.
///
/// Why. A region is one gapless run and the benchmark's transfer rule labels it only when
/// it covers half the target domain, so a 200-residue domain needs a single clean
/// 100-residue run: the exact-match ceiling in a different coat. Two runs on one diagonal
/// separated by a stretch the give-up margin would not cross are one alignment with a bad patch in
/// it, and Karlin & Altschul 1993 give the statistic for the sum of their scores.
///
/// The chain spans from the first region's start to the last region's end on both
/// sequences; `n_shared` is summed, `n_mismatches` is recounted over the whole span (the
/// gap's disagreements included, so the span is honest about what it contains),
/// `n_chained` is the number of members. `tfidf` is summed over the members and `mean_idf`
/// divides it by the summed `n_shared`. Its E-value is the sum P-value times the number
/// of targets: each member's normalised score is lambda S_i - ln(K m n_t) with n_t the
/// target length, so for a single region this reduces to the per-region E within the
/// approximation n = N n_t, when K and r_database come from a `KaArea::Residues` fit. So a
/// chained row's `evalue` uses N n_t for the database size and an unchained row's uses the
/// database's residues n; the two are close but not the same formula. An unchained row of a
/// `KaArea::ScoreLength` fit counts fewer places, and a chain, which keeps m n_t with that
/// fit's smaller r_database, gets a higher E-value, more so with each member (`docs/evalue.md`).
///
/// Members must each have a positive normalised score: the sum statistic assumes it, and
/// a member at or below 0 lowers the sum, which would give the chain a worse E-value than
/// its strongest member alone. Such a region stays its own row and closes the open chain.
/// Even with every member positive, the sum statistic charges for the chance of finding that
/// many regions, so a weak member can cost the chain more than it adds: a chain whose E-value
/// is higher than its strongest member's own is not made. Its end member with the lower
/// normalised score is written as its own row and the rest is chained again, together with the
/// region that closed the chain, so a weak region at the end of a domain-length chain costs
/// only itself.
/// A region whose own Pr(same) is too high for a positive lambda (2/3 or more at mismatch
/// penalty 2) is never a member: it has no Karlin-Altschul E-value to compare, and its
/// written E-value is the run E-value times the step factor (`run_step`). A region with no
/// Pr(same) at all is scored at the pair's lambda; `compare` sets every region's Pr(same)
/// before chaining, so in practice that happens only when `chain_regions` is called directly.
/// So the lowest E-value among the rows never rises when chaining is turned on, and a search
/// that keeps a pair by that value keeps it with chaining too. The comparison is between the
/// E-values the rows are written with, which use different search sizes (N n_t for the chain, n
/// for a single region, above): for a target longer than the mean a chain has to beat its
/// member by that ratio to be made, and for a shorter one it can be made a little weaker. With
/// a `KaArea::ScoreLength` fit it has to beat it by more, so fewer chains are made.
/// Members must be colinear (each starts after the previous one ends, on both sequences)
/// and within `chain_max_shift` diagonals of the first member, so a chain's net indel is
/// at most that size. With a shift the query
/// and target spans differ in length; `length` is the query span, `n_mismatches` is the
/// members' sum (the gaps are not scored either way) and the sum statistic is what
/// carries the evidence.
pub fn chain_regions(regions: Vec<MatchedRegion>, pair: &ChainContext<'_>) -> Vec<MatchedRegion> {
    if regions.len() < 2 {
        return regions;
    }
    let (Some(q_raw), Some(t_raw)) = (pair.q_raw, pair.t_raw) else {
        return regions;
    };
    let chainer = chainer(pair, q_raw, t_raw);
    let mut sorted = regions;
    sorted.sort_by_key(|r| (r.start, r.target_start));
    let mut out: Vec<MatchedRegion> = Vec::with_capacity(sorted.len());
    chainer.chain_in_order(sorted, &mut out);
    out.sort_by_key(|r| r.start);
    out
}

/// One pair's scoring and merging rules for `chain_regions`.
struct Chainer<'p, 'a, A: Fn(u8, u8) -> bool> {
    /// The pair's encoded sequences, extension settings and Karlin-Altschul values.
    pair: &'p ChainContext<'a>,
    /// The query's amino acids, for a chained row's `subseq`.
    q_raw: &'a str,
    /// The target's amino acids, for a chained row's `target_subseq`.
    t_raw: &'a str,
    /// Whether two encoded residues count as the same class, an ambiguous residue agreeing
    /// with either class it stands for.
    agree: A,
    /// ln(m n_t), the search size of one target.
    ln_mn: f64,
    /// ln(K m n_t), subtracted from each member's score in nats.
    ln_kmn: f64,
}

/// The `Chainer` for one pair.
fn chainer<'p, 'a>(
    pair: &'p ChainContext<'a>,
    q_raw: &'a str,
    t_raw: &'a str,
) -> Chainer<'p, 'a, impl Fn(u8, u8) -> bool> {
    let ln_mn = (pair.m * pair.n_t).ln();
    let agree = residues_agree(pair.moltype);
    Chainer { pair, q_raw, t_raw, agree, ln_mn, ln_kmn: pair.k.ln() + ln_mn }
}

impl<A: Fn(u8, u8) -> bool> Chainer<'_, '_, A> {
    /// A member's raw score, counted over its own span with an ambiguous residue agreeing
    /// with either class it stands for, as the chain's recount does. Counted here rather
    /// than read from n_mismatches so that every member is scored by this one rule,
    /// whichever function built it.
    fn raw_score(&self, r: &MatchedRegion) -> f64 {
        let (q, t) = (self.pair.q, self.pair.t);
        let (qs, qe, ts) = (r.start as usize, r.end as usize, r.target_start as usize);
        let agree = &self.agree;
        let mismatches = q[qs..qe].iter().zip(&t[ts..]).filter(|&(&a, &b)| !agree(a, b)).count();
        let penalty = self.pair.params.scoring.mismatch_penalty;
        (qe - qs - mismatches) as f64 - penalty * mismatches as f64
    }

    /// The lambda of the member's own pr_same, the one its ka_evalue was computed with; the
    /// pair's lambda when it has none.
    fn member_lambda(&self, r: &MatchedRegion) -> f64 {
        let penalty = self.pair.params.scoring.mismatch_penalty;
        r.pr_same.map_or(self.pair.ka_lambda, |p| {
            karlin_altschul_lambda(p, penalty) * self.pair.r_database
        })
    }

    /// lambda_i S_i - ln(K m n_t): a member's score in nats less the size of the search.
    fn normalised(&self, r: &MatchedRegion) -> f64 {
        self.member_lambda(r) * self.raw_score(r) - self.ln_kmn
    }

    fn diagonal(r: &MatchedRegion) -> i64 {
        r.target_start as i64 - r.start as i64
    }

    /// Greedy colinear chaining in query order. A region that cannot be a member is written
    /// as its own row and closes the open chain, so the regions on either side of it are
    /// chained apart. Greedy, not optimal: two interleaved chains on far-apart diagonals would
    /// be split at each alternation, which is the conservative outcome. `sorted` is in (query
    /// start, target start) order.
    fn chain_in_order(&self, sorted: Vec<MatchedRegion>, out: &mut Vec<MatchedRegion>) {
        let mut segment: Vec<MatchedRegion> = Vec::new();
        for r in sorted {
            if self.can_join(&r) {
                segment.push(r);
            } else {
                self.chain_segment(std::mem::take(&mut segment), out);
                out.push(r);
            }
        }
        self.chain_segment(segment, out);
    }

    /// A region can be a member when its own Pr(same) gives a positive lambda and its
    /// normalised score is positive. A region with no positive lambda has no
    /// Karlin-Altschul E-value, so `close` could not see the run-step E-value it is written
    /// with; its normalised score is -ln(K m n_t), positive only when K m n_t < 1 (a small K
    /// and short sequences).
    fn can_join(&self, r: &MatchedRegion) -> bool {
        self.member_lambda(r) > 0.0 && self.normalised(r) > 0.0
    }

    /// Chains a run of regions that can all be members, in query order. A region joins the
    /// open chain when `follows` allows it; otherwise the chain is closed and the region is
    /// tried again, against whatever `close` gives back.
    fn chain_segment(&self, segment: Vec<MatchedRegion>, out: &mut Vec<MatchedRegion>) {
        let mut pending: VecDeque<MatchedRegion> = segment.into();
        let mut chain: Vec<MatchedRegion> = Vec::new();
        loop {
            match pending.pop_front() {
                Some(r) if chain.last().is_none_or(|last| self.follows(&chain[0], last, &r)) => {
                    chain.push(r);
                }
                Some(r) => {
                    pending.push_front(r);
                    self.close(&mut chain, &mut pending, out);
                }
                None if chain.is_empty() => return,
                None => self.close(&mut chain, &mut pending, out),
            }
        }
    }

    /// Whether `r` can join a chain whose first member is `first` and last member is
    /// `last`: it starts after `last` ends on both sequences, within the gap cap on the
    /// query, and within `chain_max_shift` diagonals of `first`.
    fn follows(&self, first: &MatchedRegion, last: &MatchedRegion, r: &MatchedRegion) -> bool {
        let params = self.pair.params;
        let colinear = r.start >= last.end && r.target_start >= last.target_end;
        let gap_ok = colinear && r.start - last.end <= params.chain_max_gap;
        let shift = (Self::diagonal(first) - Self::diagonal(r)).unsigned_abs();
        gap_ok && shift <= u64::from(params.chain_max_shift)
    }

    /// The chain's E-value: the sum P-value of its members times the number of targets.
    fn chain_evalue(&self, chain: &[MatchedRegion]) -> (f64, f64) {
        let t_sum: f64 = chain.iter().map(|x| self.normalised(x)).sum();
        let ln_p = karlin_altschul_sum_ln_p(t_sum, chain.len() as u32);
        (ln_p, ln_p.exp() * self.pair.n_targets)
    }

    /// Writes the open chain to `out` and leaves it empty. A chain whose E-value is higher
    /// than its strongest member's own is not made: its end member with the lower
    /// normalised score is written as its own row, and the rest go back to the front of
    /// `pending`, ahead of the region that closed the chain. So they are chained again with
    /// the gap and shift caps checked against their new first member, and that region can
    /// still join them. Each such step writes one region, so chaining ends.
    fn close(
        &self,
        chain: &mut Vec<MatchedRegion>,
        pending: &mut VecDeque<MatchedRegion>,
        out: &mut Vec<MatchedRegion>,
    ) {
        if chain.len() < 2 {
            out.append(chain);
            return;
        }
        let (ln_p, chain_evalue) = self.chain_evalue(chain);
        let best_member = chain.iter().filter_map(|x| x.ka_evalue).min_by(f64::total_cmp);
        if best_member.is_some_and(|best| chain_evalue > best) {
            let last = chain.len() - 1;
            let weaker_end =
                if self.normalised(&chain[0]) < self.normalised(&chain[last]) { 0 } else { last };
            out.push(chain.remove(weaker_end));
            while let Some(member) = chain.pop() {
                pending.push_front(member);
            }
            return;
        }
        out.push(self.merge(chain, ln_p, chain_evalue));
        chain.clear();
    }

    /// One row spanning the chain, from its first member's start to its last member's end.
    fn merge(&self, chain: &[MatchedRegion], ln_p: f64, chain_evalue: f64) -> MatchedRegion {
        let (q, t) = (self.pair.q, self.pair.t);
        let first = &chain[0];
        let last = &chain[chain.len() - 1];
        let (qs, qe) = (first.start as usize, last.end as usize);
        let (ts, te) = (first.target_start as usize, last.target_end as usize);
        let mut merged = first.clone();
        merged.end = qe as u32;
        merged.target_end = te as u32;
        merged.length = (qe - qs) as u32;
        merged.n_shared = chain.iter().map(|x| x.n_shared).sum();
        // Recount over the span only when every member is on the first member's diagonal.
        // First and last on one diagonal is not enough: with a middle member shifted, the
        // zip would compare it one residue off and count its matches as mismatches.
        let one_diagonal = chain.iter().all(|x| Self::diagonal(x) == Self::diagonal(first));
        let agree = &self.agree;
        merged.n_mismatches = if one_diagonal {
            q[qs..qe].iter().zip(&t[ts..te]).filter(|&(&a, &b)| !agree(a, b)).count() as u32
        } else {
            chain.iter().map(|x| x.n_mismatches).sum()
        };
        merged.n_chained = chain.len() as u32;
        merged.run_length = chain.iter().map(|x| x.run_length).max().unwrap_or(0);
        merged.subseq = self.q_raw[qs..qe].to_string();
        merged.target_subseq = self.t_raw[ts..te].to_string();
        merged.moltype_seq = String::from_utf8_lossy(&t[ts..te]).into_owned();
        merged.ka_evalue = Some(chain_evalue);
        // Bits on the same scale as a single region, whose bits are (lambda S - ln K) / ln 2.
        // For one member -ln P = lambda S - ln(K m n_t), so adding ln(m n_t) back puts the
        // size of the search where a single region has it: in the E-value, not the bits.
        merged.ka_bits = ((self.ln_mn - ln_p) / std::f64::consts::LN_2).max(0.0);
        // The expectation and enrichment sum over the members, like n_shared.
        merged.expected_shared_kmers = chain.iter().map(|x| x.expected_shared_kmers).sum();
        merged.enrichment = fold_enrichment(merged.n_shared, merged.expected_shared_kmers);
        // TF-IDF sums over the members' shared windows, like n_shared; the windows in the
        // gaps between members are not shared and add nothing.
        merged.tfidf = chain.iter().map(|x| x.tfidf).sum();
        merged.mean_idf = merged.tfidf / merged.n_shared as f64;
        merged
    }
}

impl ProteinSearcher {
    // Note: find_signature_by_name and get_stored_encoded_sequence were removed as they were unused.
    // If needed in the future, they can be re-added.
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sketch::{ProteinSketch, ProteinSketchStore};
    use crate::tests::test_fixtures::{
        BCL2_1_32, BCL2_1_32_KMERS_K5, NB344_DECOYS_FASTA, NB344_TARGETS_FASTA, TEST_BLC2_FASTA,
        TEST_CED9_FASTA, TEST_DECOYS_2MER_GZ, TEST_FASTA_GZ,
    };
    use approx::assert_relative_eq;
    use needletail::parse_fastx_file;
    use rstest::{fixture, rstest};
    use std::path::Path;
    use tempfile::TempDir;

    #[test]
    fn test_search_result_csv_from_result_and_region() {
        use crate::types::MolType;

        let region = MatchedRegion {
            start: 3,
            end: 9,
            subseq: "QSUBSEQ".to_string(),
            target_start: 11,
            target_end: 17,
            target_subseq: "TSUBSEQ".to_string(),
            moltype_seq: "hphph".to_string(),
            length: 6,
            n_shared: 2,
            expected_shared_kmers: 2.0,
            enrichment: 1.5,
            tfidf: 7.0,
            mean_idf: 3.5,
            ..MatchedRegion::unscored("q", "t", &MolType::new("hp_lehninger2").unwrap())
        };

        let result = SearchResult {
            query_name: "query1".to_string(),
            query_md5: "qmd5".to_string(),
            target_name: "target1".to_string(),
            target_md5: "tmd5".to_string(),
            containment: 0.5,
            n_intersecting_hashes: 7,
            ksize: 5,
            scaled: 1,
            moltype: "hp_lehninger2".to_string(),
            jaccard: 0.25,
            max_containment: 0.6,
            average_abund: 2.0,
            median_abund: 2.0,
            std_abund: 0.5,
            containment_target_in_query: 0.4,
            f_weighted_target_in_query: 0.3,
            query_tfidf: 1.5,
            coverage_score: 2.5,
            mean_matched_kmer_freq: 0.1,
            sum_matched_kmer_freq: 0.7,
            query_expected_shared_kmers: 3.0,
            query_enrichment: 2.33,
            joint_kmer_freq: 0.05,
            region_search_space: 300,
            db_n_targets: 25,
            db_n_kmers: 7629,
            run_n_queries: 4,
            pr_same_from: PrSameScope::RegionScaled,
            matched_regions: vec![],
        };

        let row = SearchResultCsv::from_result_and_region(&result, &region, false);

        // Fields carried from the SearchResult.
        assert_eq!(row.query_name, "query1");
        assert_eq!(row.target_md5, "tmd5");
        assert_eq!(row.n_intersecting_hashes, 7);
        assert_eq!(row.ksize, 5);
        assert_eq!(row.containment, 0.5);
        assert_eq!(row.query_tfidf, 1.5);
        assert_eq!(row.coverage_score, 2.5);
        // Fields carried from the MatchedRegion.
        assert_eq!(row.region_start, 3);
        assert_eq!(row.region_end, 9);
        assert_eq!(row.region_subseq, "QSUBSEQ");
        assert_eq!(row.target_start, 11);
        assert_eq!(row.target_subseq, "TSUBSEQ");
        assert_eq!(row.moltype_seq, "hphph");
        assert_eq!(row.region_length, 6);
        // Region-scoped stat columns are copied straight from the region.
        assert_eq!(row.region_n_shared_kmers, 2);
        assert_eq!(row.region_expected_shared_kmers, 2.0);
        assert_eq!(row.region_enrichment, 1.5);
        assert_eq!(row.region_tfidf, 7.0);
        assert_eq!(row.region_mean_idf, 3.5);
        // region_search_space, db_n_targets, db_n_kmers, and run_n_queries travel as
        // separate columns, never folded into a p-value.
        assert_eq!(row.region_search_space, 300);
        assert_eq!(row.db_n_targets, 25);
        assert_eq!(row.db_n_kmers, 7629);
        assert_eq!(row.run_n_queries, 4);
        assert_eq!(row.pr_same_from, PrSameScope::RegionScaled);
        // The CSV writes the rule as `--pr-same-from` takes it.
        let mut writer = csv::Writer::from_writer(vec![]);
        writer.serialize(&row).unwrap();
        let text = String::from_utf8(writer.into_inner().unwrap()).unwrap();
        let mut lines = text.lines().map(|line| line.split(',').collect::<Vec<_>>());
        let (header, values) = (lines.next().unwrap(), lines.next().unwrap());
        let column = header.iter().position(|&h| h == "pr_same_from").unwrap();
        assert_eq!(values[column], "region-scaled");
    }

    #[allow(dead_code)] // Test data structure - fields may be used for comparison
    struct ExpectedSimilarity {
        ksize: usize,
        n_intersecting_hashes: usize,
        containment: f64,
        jaccard: f64,
        max_containment: f64,
        containment_target_in_query: f64,
        average_abund: f64,
        median_abund: f64,
        std_abund: f64,
        matched_regions_count: usize,
    }

    /// Expected matched region structure for testing
    struct ExpectedMatchedRegion {
        subseq: &'static str,
        moltype_seq: &'static str,
        target_subseq: &'static str,
        start: u32,
        end: u32,
        target_start: u32,
        target_end: u32,
    }

    /// Expected matched regions structure for testing
    #[allow(dead_code)] // Test data structure - fields may be used for comparison
    struct ExpectedMatchedRegions {
        ksize: usize,
        total_regions: usize,
        // Just check first, last, and any specific "landmark" regions
        first: ExpectedMatchedRegion,
        last: ExpectedMatchedRegion,
        // Optional: a specific region to find by subseq
        landmark: Option<ExpectedMatchedRegion>,
    }

    const MATCHED_REGIONS_K12: ExpectedMatchedRegions = ExpectedMatchedRegions {
        ksize: 12,
        total_regions: 13,
        first: ExpectedMatchedRegion {
            subseq: "FTHRIRQNGMEW",
            moltype_seq: "hppphppphhph",
            target_subseq: "FSRRYRRDFAEM",
            start: 87,
            end: 99,
            target_start: 103,
            target_end: 115,
        },
        last: ExpectedMatchedRegion {
            subseq: "GVVVCGRMMFSLK",
            moltype_seq: "hhhhphphhhphp",
            target_subseq: "LYGPSMRPLFDFS",
            start: 267,
            end: 280,
            target_start: 200,
            target_end: 213,
        },
        landmark: Some(ExpectedMatchedRegion {
            subseq: "QCPMSYGRLIGLISFGGFV",
            moltype_seq: "pphhphhphhhhhphhhhh",
            target_subseq: "RDGVNWGRIVAFFEFGGVM",
            start: 162,
            end: 181,
            target_start: 138,
            target_end: 157,
        }),
    };

    const MATCHED_REGIONS_K15: ExpectedMatchedRegions = ExpectedMatchedRegions {
        ksize: 15,
        total_regions: 1,
        first: ExpectedMatchedRegion {
            subseq: "QCPMSYGRLIGLISFGGFV",
            moltype_seq: "pphhphhphhhhhphhhhh",
            target_subseq: "RDGVNWGRIVAFFEFGGVM",
            start: 162,
            end: 181,
            target_start: 138,
            target_end: 157,
        },
        last: ExpectedMatchedRegion {
            subseq: "QCPMSYGRLIGLISFGGFV",
            moltype_seq: "pphhphhphhhhhphhhhh",
            target_subseq: "RDGVNWGRIVAFFEFGGVM",
            start: 162,
            end: 181,
            target_start: 138,
            target_end: 157,
        },
        landmark: None,
    };

    #[fixture]
    fn temp_dir() -> TempDir {
        TempDir::new().unwrap()
    }

    #[fixture]
    fn ced9_record() -> (String, String) {
        read_first_fasta_record(TEST_CED9_FASTA).unwrap()
    }

    #[fixture]
    fn bcl2_record() -> (String, String) {
        read_first_fasta_record(TEST_BLC2_FASTA).unwrap()
    }

    #[fixture]
    fn ced9_sketch_k12() -> ProteinSketch {
        // WHY: This fixture reads the FASTA file directly. While it could depend on ced9_record(),
        // rstest's #[case] attributes don't support fixtures with dependencies. However, rstest
        // still caches this fixture, so if multiple test cases use it, the FASTA is only read once.
        // This gives us the caching benefit while maintaining compatibility with #[case] attributes.
        let (name, seq) = read_first_fasta_record(TEST_CED9_FASTA).unwrap();
        ProteinSketch::from_protein_sequence(&name, &seq, 12, 1, "hp_lehninger2").unwrap()
    }

    #[fixture]
    fn ced9_sketch_k15() -> ProteinSketch {
        let (name, seq) = read_first_fasta_record(TEST_CED9_FASTA).unwrap();
        ProteinSketch::from_protein_sequence(&name, &seq, 15, 1, "hp_lehninger2").unwrap()
    }

    #[fixture]
    fn bcl2_sketch_k12() -> ProteinSketch {
        let (name, seq) = read_first_fasta_record(TEST_BLC2_FASTA).unwrap();
        ProteinSketch::from_protein_sequence(&name, &seq, 12, 1, "hp_lehninger2").unwrap()
    }

    #[fixture]
    fn bcl2_sketch_k15() -> ProteinSketch {
        let (name, seq) = read_first_fasta_record(TEST_BLC2_FASTA).unwrap();
        ProteinSketch::from_protein_sequence(&name, &seq, 15, 1, "hp_lehninger2").unwrap()
    }

    /// A sequence against itself is one exact match over its whole length, whatever k-mers
    /// repeat inside it. BCL-2's Ala/Pro/Gly loop repeats several hp 12-mers, which used to
    /// split this into a 45-residue and a 144-residue region.
    #[rstest]
    fn self_hit_is_one_full_length_region(bcl2_sketch_k12: ProteinSketch) {
        let intersection = bcl2_sketch_k12.intersect(&bcl2_sketch_k12);
        let regions = find_matched_regions(&bcl2_sketch_k12, &bcl2_sketch_k12, &intersection);
        let full: Vec<&MatchedRegion> = regions.iter().filter(|r| r.length == 239).collect();
        assert_eq!(
            full.len(),
            1,
            "regions: {:?}",
            regions.iter().map(|r| (r.start, r.end, r.target_start)).collect::<Vec<_>>()
        );
        assert_eq!(
            (full[0].start, full[0].end, full[0].target_start, full[0].target_end),
            (0, 239, 0, 239)
        );
        // The other 16 are repeats of the Ala/Pro/Gly loop (and the tail's copy of it), all
        // off the main diagonal.
        assert_eq!(regions.len(), 17);
        assert!(regions.iter().all(|r| r.length == 239 || r.start != r.target_start));
    }

    /// Two target positions for one query k-mer must not break the run the first one
    /// continues: (80, 253) and (81, 254) are consecutive on their diagonal even though
    /// (81, 170) sorts between them by query position.
    #[rstest]
    fn a_repeated_kmer_does_not_split_the_run_on_the_other_diagonal(
        bcl2_sketch_k12: ProteinSketch,
        ced9_sketch_k12: ProteinSketch,
    ) {
        let intersection = bcl2_sketch_k12.intersect(&ced9_sketch_k12);
        let regions = find_matched_regions(&bcl2_sketch_k12, &ced9_sketch_k12, &intersection);
        let run =
            regions.iter().find(|r| r.start == 80 && r.target_start == 253).expect("run at 80/253");
        assert_eq!((run.end, run.target_end, run.length), (93, 266, 13));
        assert!(regions.iter().any(|r| r.start == 81 && r.target_start == 170 && r.length == 12));
    }

    /// Every region's `target_subseq` is the named target's residues at
    /// `target_start..target_end`, and `subseq` is the query's at `start..end`.
    fn assert_subseqs_match_coordinates(
        results: &[SearchResult],
        query: &str,
        targets: &HashMap<&str, &str>,
    ) {
        for r in results {
            let target = targets[r.target_name.as_str()];
            for m in &r.matched_regions {
                assert_eq!(m.subseq, &query[m.start as usize..m.end as usize], "{m:?}");
                assert_eq!(
                    m.target_subseq,
                    &target[m.target_start as usize..m.target_end as usize],
                    "target {} region {m:?}",
                    r.target_name
                );
            }
        }
    }

    /// Two entries whose 5-mer sets are equal but whose sequences differ (a poly-A run of 5
    /// and of 8: both hold AAAAA and nothing else the other lacks) are two targets, each
    /// reported with its own residues and coordinates, because the index keys entries by
    /// their residues, not their k-mer set. The query has a run of 7, so it is neither
    /// entry: a query whose key equals a target's is skipped as a self-match. Drawn as dot plots in
    /// `docs/images/same_kmer_set_polyA5_polyA8_protein20_k5.png`
    /// (`scripts/plot_same_kmer_set_targets.py`).
    #[test]
    fn same_kmer_set_different_sequence_is_its_own_target() -> Result<()> {
        let short = "MKTWLRDEHPAAAAACYFNQSGV";
        let long = "MKTWLRDEHPAAAAAAAACYFNQSGV";
        let query = "MKTWLRDEHPAAAAAAACYFNQSGV";
        let temp_dir = TempDir::new()?;
        let fasta = temp_dir.path().join("db.fasta");
        std::fs::write(&fasta, format!(">short\n{short}\n>long\n{long}\n"))?;
        let index = ProteomeIndex::new(temp_dir.path().join("db"), 5, 1, "protein20", true)?;
        index.process_fasta(&fasta, 0, DEFAULT_BATCH_SIZE)?;
        assert_eq!(index.signature_count(), 2);
        assert!(index.aliases()?.is_empty());
        let searcher = ProteinSearcher::new(index)?;

        let q = ProteinSketch::from_protein_sequence("q", query, 5, 1, "protein20")?;
        let results = searcher.search_one(&q, &SearchFilters::default(), 1);
        let mut names: Vec<&str> = results.iter().map(|r| r.target_name.as_str()).collect();
        names.sort();
        assert_eq!(names, ["long", "short"]);
        assert_subseqs_match_coordinates(
            &results,
            query,
            &HashMap::from([("short", short), ("long", long)]),
        );
        // Each target's regions are its own runs of shared 5-mers: (query start, end, target
        // start, end). The poly-A runs also line up off the main diagonal.
        let coordinates = |name: &str| -> Vec<(u32, u32, u32, u32)> {
            let r = results.iter().find(|r| r.target_name == name).unwrap();
            assert_eq!(r.n_intersecting_hashes, 19, "{name}");
            r.matched_regions
                .iter()
                .map(|m| (m.start, m.end, m.target_start, m.target_end))
                .collect()
        };
        assert_eq!(coordinates("short"), [(0, 15, 0, 15), (11, 16, 10, 15), (12, 25, 10, 23)]);
        assert_eq!(
            coordinates("long"),
            [
                (0, 17, 0, 17),
                (10, 25, 11, 26),
                (10, 16, 12, 18),
                (10, 15, 13, 18),
                (11, 17, 10, 16),
                (12, 17, 10, 15)
            ]
        );
        Ok(())
    }

    /// Two entries with the same sequence are stored once; a hit on it is reported under
    /// both names, with the same statistics and regions, each region naming its own entry.
    #[test]
    fn identical_entries_are_each_reported() -> Result<()> {
        let (bcl2_name, bcl2) = read_first_fasta_record(TEST_BLC2_FASTA)?;
        let (_, ced9) = read_first_fasta_record(TEST_CED9_FASTA)?;
        let temp_dir = TempDir::new()?;
        let fasta = temp_dir.path().join("db.fasta");
        std::fs::write(&fasta, format!(">{bcl2_name}\n{bcl2}\n>copy of BCL2\n{bcl2}\n"))?;
        let index = ProteomeIndex::new(temp_dir.path().join("db"), 12, 1, "hp_lehninger2", true)?;
        index.process_fasta(&fasta, 0, DEFAULT_BATCH_SIZE)?;
        assert_eq!(index.signature_count(), 1);
        let searcher = ProteinSearcher::new(index)?;

        let query = ProteinSketch::from_protein_sequence("ced9", &ced9, 12, 1, "hp_lehninger2")?;
        let results = searcher.search_one(&query, &SearchFilters::default(), 1);
        let mut names: Vec<&str> = results.iter().map(|r| r.target_name.as_str()).collect();
        names.sort();
        assert_eq!(names, ["copy of BCL2", bcl2_name.as_str()]);
        let copy = results.iter().find(|r| r.target_name == "copy of BCL2").unwrap();
        let original = results.iter().find(|r| r.target_name == bcl2_name).unwrap();
        assert_eq!(copy.db_n_targets, 1);
        assert_eq!(original.db_n_targets, 1);
        // The fit counts the stored sequence's regions once, not once per name.
        let bins = searcher.calibration_bins(&[(String::new(), query.clone())]).counts;
        assert_eq!(bins.n_regions(), original.matched_regions.len() as u64);
        assert_eq!(copy.target_md5, original.target_md5);
        assert_eq!(copy.n_intersecting_hashes, original.n_intersecting_hashes);
        assert_eq!(copy.matched_regions.len(), original.matched_regions.len());
        assert!(copy.matched_regions.iter().all(|m| m.target_name == "copy of BCL2"));
        assert!(original.matched_regions.iter().all(|m| m.target_name == bcl2_name));
        assert_subseqs_match_coordinates(
            &results,
            &ced9,
            &HashMap::from([("copy of BCL2", bcl2.as_str()), (bcl2_name.as_str(), &bcl2)]),
        );
        Ok(())
    }

    /// A query with the same sequence as a database entry does not hit that entry, whether
    /// it comes from a FASTA file or the index is searched against itself. BCL-2 searched
    /// against an index of BCL-2 and Ced-9 lists only Ced-9, and all-vs-all on that index
    /// lists BCL-2 against Ced-9 and Ced-9 against BCL-2. Drawn in
    /// `docs/images/self_match_skip_bcl2_ced9_hp_lehninger2_k12.png`
    /// (`scripts/plot_self_match_skip.py`).
    #[test]
    fn query_identical_to_an_entry_is_skipped() -> Result<()> {
        let (bcl2_name, bcl2) = read_first_fasta_record(TEST_BLC2_FASTA)?;
        let (ced9_name, ced9) = read_first_fasta_record(TEST_CED9_FASTA)?;
        let temp_dir = TempDir::new()?;
        let fasta = temp_dir.path().join("db.fasta");
        std::fs::write(&fasta, format!(">{bcl2_name}\n{bcl2}\n>{ced9_name}\n{ced9}\n"))?;
        let index = ProteomeIndex::new(temp_dir.path().join("db"), 12, 1, "hp_lehninger2", true)?;
        index.process_fasta(&fasta, 0, DEFAULT_BATCH_SIZE)?;
        let searcher = ProteinSearcher::new(index)?;

        let query = ProteinSketch::from_protein_sequence("bcl2", &bcl2, 12, 1, "hp_lehninger2")?;
        let results = searcher.search_one(&query, &SearchFilters::default(), 1);
        let names: Vec<&str> = results.iter().map(|r| r.target_name.as_str()).collect();
        assert_eq!(names, [ced9_name.as_str()]);

        let all = searcher.search_all_vs_all(&SearchFilters::default())?;
        let mut pairs: Vec<(&str, &str)> =
            all.iter().map(|r| (r.query_name.as_str(), r.target_name.as_str())).collect();
        pairs.sort();
        assert_eq!(
            pairs,
            [(bcl2_name.as_str(), ced9_name.as_str()), (ced9_name.as_str(), bcl2_name.as_str())]
        );
        Ok(())
    }

    /// Two entries with different names and the same sequence are one stored sequence, so
    /// all-vs-all never pairs them: the skip in `compare()` is by sequence, not by name.
    /// CED9_CAEEL still finds the sequence under both names.
    #[test]
    fn entries_sharing_a_sequence_are_not_paired() -> Result<()> {
        let (bcl2_name, bcl2) = read_first_fasta_record(TEST_BLC2_FASTA)?;
        let (ced9_name, ced9) = read_first_fasta_record(TEST_CED9_FASTA)?;
        let copy_name = "BCL2_COPY";
        let temp_dir = TempDir::new()?;
        let fasta = temp_dir.path().join("db.fasta");
        std::fs::write(
            &fasta,
            format!(">{bcl2_name}\n{bcl2}\n>{copy_name}\n{bcl2}\n>{ced9_name}\n{ced9}\n"),
        )?;
        let index = ProteomeIndex::new(temp_dir.path().join("db"), 12, 1, "hp_lehninger2", true)?;
        index.process_fasta(&fasta, 0, DEFAULT_BATCH_SIZE)?;
        let searcher = ProteinSearcher::new(index)?;

        let all = searcher.search_all_vs_all(&SearchFilters::default())?;
        let mut pairs: Vec<(&str, &str)> =
            all.iter().map(|r| (r.query_name.as_str(), r.target_name.as_str())).collect();
        pairs.sort_unstable();
        // As a target, the stored sequence is reported under both names. As a query it runs
        // once, under the name it was first indexed with.
        assert_eq!(
            pairs,
            [
                (bcl2_name.as_str(), ced9_name.as_str()),
                (ced9_name.as_str(), copy_name),
                (ced9_name.as_str(), bcl2_name.as_str()),
            ]
        );
        Ok(())
    }

    /// Read the first record from a FASTA file and return name and sequence.
    ///
    /// WHY: This helper function eliminates code duplication in tests. It provides a simple
    /// way to read FASTA records for testing purposes without the complexity of the full
    /// fasta module API.
    fn read_first_fasta_record<P: AsRef<Path>>(path: P) -> Result<(String, String)> {
        let mut reader = parse_fastx_file(path)
            .map_err(|e| anyhow::anyhow!("Failed to parse FASTA file: {}", e))?;

        let record = match reader.next() {
            Some(Ok(record)) => record,
            Some(Err(e)) => return Err(anyhow::anyhow!("Failed to read FASTA record: {}", e)),
            None => return Err(anyhow::anyhow!("No sequence found in FASTA file")),
        };

        let sequence = String::from_utf8(record.seq().to_vec())
            .map_err(|e| anyhow::anyhow!("Invalid UTF-8 in sequence: {}", e))?;
        let name = String::from_utf8(record.id().to_vec())
            .map_err(|e| anyhow::anyhow!("Invalid UTF-8 in name: {}", e))?;

        Ok((name, sequence))
    }

    /// The first record whose id contains `id`, as (name, sequence).
    fn read_fasta_record<P: AsRef<Path>>(path: P, id: &str) -> Result<(String, String)> {
        let mut reader = parse_fastx_file(path)?;
        while let Some(record) = reader.next() {
            let record = record?;
            let name = String::from_utf8(record.id().to_vec())?;
            if name.contains(id) {
                return Ok((name, String::from_utf8(record.seq().to_vec())?));
            }
        }
        anyhow::bail!("no record with id containing {id}")
    }

    /// Test search functionality similar to the Python tests
    #[test]
    fn test_search_basic() -> Result<()> {
        // Create temporary directory for test data
        let temp_dir = TempDir::new()?;
        let temp_path = temp_dir.path();

        // Use BCL2 as query and CED9 as target - they should match via HP encoding
        // WHY: The compare() function skips self-matches by checking MD5 sums, so we
        // need to use different proteins. BCL2 and CED9 are known to match via HP encoding.
        let query_fasta = TEST_BLC2_FASTA;
        let target_fasta = TEST_CED9_FASTA;

        // Create target index (CED9)
        let target_index_path = temp_path.join("target_index");
        let target_index = ProteomeIndex::new(
            &target_index_path,
            15,              // ksize - k=15 is where BCL2/CED9 have good HP overlap
            1,               // scaled
            "hp_lehninger2", // moltype
            false,           // store_raw_sequences
        )?;

        target_index.process_fasta(target_fasta, DEFAULT_PROGRESS_INTERVAL, DEFAULT_BATCH_SIZE)?;

        // Create searcher
        let searcher = ProteinSearcher::new(target_index)?;

        // Create query index (BCL2)
        let query_index_path = temp_path.join("query_index");
        let query_index = ProteomeIndex::new(
            &query_index_path,
            15,              // ksize
            1,               // scaled
            "hp_lehninger2", // moltype
            false,           // store_raw_sequences
        )?;

        query_index.process_fasta(query_fasta, DEFAULT_PROGRESS_INTERVAL, DEFAULT_BATCH_SIZE)?;

        // Get query signatures
        query_index.load_state()?;
        let query_signatures: Vec<_> =
            query_index.get_signatures().iter().map(|entry| entry.value().clone()).collect();

        assert!(!query_signatures.is_empty(), "Should have at least one query signature");

        // Perform search
        let results = searcher.search(&query_signatures, &SearchFilters::default())?;

        // Should find at least one match (BCL2 vs CED9 via HP encoding)
        assert!(!results.is_empty(), "Should find at least one match between BCL2 and CED9");

        // Check that the first result has reasonable values
        let first_result = &results[0];
        assert!(
            first_result.query_name.contains("BCL2_HUMAN")
                || first_result.query_name.contains("Q07817"),
            "Query should be BCL2, got: {}",
            first_result.query_name
        );
        assert!(
            first_result.target_name.contains("CED9_CAEEL")
                || first_result.target_name.contains("P41958"),
            "Target should be CED9, got: {}",
            first_result.target_name
        );
        // BCL2 and CED9 share HP k-mers, so containment should be > 0
        assert!(first_result.containment > 0.0, "Should have positive containment");
        assert!(first_result.jaccard > 0.0, "Should have positive jaccard");
        assert!(first_result.n_intersecting_hashes > 0, "Should have intersecting hashes");

        Ok(())
    }

    /// Each of `SearchFilters`'s rejection checks, exercised on its own, rejects an
    /// otherwise-real BCL2/CED9 match: threshold, min_shared_kmers and max_evalue. Every other
    /// field is left at its permissive default in each case, so the field under test is what
    /// causes the rejection, not some other, stricter field.
    #[test]
    fn test_search_filters_reject_candidates() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let temp_path = temp_dir.path();

        let target_index_path = temp_path.join("target_index");
        let target_index = ProteomeIndex::new(&target_index_path, 15, 1, "hp_lehninger2", false)?;
        target_index.process_fasta(
            TEST_CED9_FASTA,
            DEFAULT_PROGRESS_INTERVAL,
            DEFAULT_BATCH_SIZE,
        )?;
        let searcher = ProteinSearcher::new(target_index)?;

        let query_index_path = temp_path.join("query_index");
        let query_index = ProteomeIndex::new(&query_index_path, 15, 1, "hp_lehninger2", false)?;
        query_index.process_fasta(
            TEST_BLC2_FASTA,
            DEFAULT_PROGRESS_INTERVAL,
            DEFAULT_BATCH_SIZE,
        )?;
        query_index.load_state()?;
        let query_signatures: Vec<_> =
            query_index.get_signatures().iter().map(|entry| entry.value().clone()).collect();

        // Sanity check: with permissive filters, this pair does match.
        let unfiltered = searcher.search(&query_signatures, &SearchFilters::default())?;
        assert!(!unfiltered.is_empty(), "BCL2 vs CED9 should match with no filtering");

        // containment is always <= 1.0, so this threshold rejects every candidate.
        let threshold_filtered = searcher.search(
            &query_signatures,
            &SearchFilters { threshold: 1.1, ..SearchFilters::default() },
        )?;
        assert!(threshold_filtered.is_empty(), "threshold: 1.1 should reject every candidate");

        // No real match shares more k-mers than usize::MAX.
        let min_shared_kmers_filtered = searcher.search(
            &query_signatures,
            &SearchFilters { min_shared_kmers: usize::MAX, ..SearchFilters::default() },
        )?;
        assert!(
            min_shared_kmers_filtered.is_empty(),
            "min_shared_kmers: usize::MAX should reject every candidate"
        );

        // Every pair here has an E-value far above the smallest positive f64, so this cap
        // rejects them all. (A long enough exact run can underflow to 0 and would pass it.)
        let evalue_filtered = searcher.search(
            &query_signatures,
            &SearchFilters { max_evalue: f64::MIN_POSITIVE, ..SearchFilters::default() },
        )?;
        assert!(evalue_filtered.is_empty(), "an E-value cap of MIN_POSITIVE rejects all");

        Ok(())
    }

    /// The sketch of the first protein in `fasta`, built through a throwaway index the same
    /// way a search builds its queries.
    fn sketch_first_record(fasta: &str, ksize: u32, alphabet: &str) -> ProteinSketch {
        let temp_dir = TempDir::new().expect("temp dir");
        let index = ProteomeIndex::new(temp_dir.path(), ksize, 1, alphabet, false).expect("index");
        index.process_fasta(fasta, 0, DEFAULT_BATCH_SIZE).expect("process fasta");
        index.load_state().expect("load state");
        let first = index.get_signatures().iter().next().expect("one record").value().clone();
        first
    }

    /// `candidate_targets` counts shared k-mers from protein ID lists only. The counts must
    /// equal the intersections `compare` computes from the signatures, or the early filter
    /// would drop pairs `compare` keeps. Checked for BCL2 (k=15, hp_lehninger2) against every
    /// protein in the test FASTA, at each `min_shared_kmers` from 1 to 3.
    #[test]
    fn test_candidate_targets_match_signature_intersections() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let target_index = ProteomeIndex::new(temp_dir.path(), 15, 1, "hp_lehninger2", true)?;
        target_index.process_fasta(TEST_FASTA_GZ, 0, DEFAULT_BATCH_SIZE)?;
        let searcher = ProteinSearcher::new(target_index)?;
        let query = sketch_first_record(TEST_BLC2_FASTA, 15, "hp_lehninger2");
        let prepared = searcher.prepare_query(&query);

        let mut n_candidates = Vec::new();
        for min_shared_kmers in 1..=3 {
            let filters = SearchFilters { min_shared_kmers, ..SearchFilters::default() };
            let mut found = searcher.candidate_targets(&prepared, &filters);
            found.sort_unstable();
            let expected: Vec<u32> = (0..searcher.target_list.len() as u32)
                .filter(|&idx| {
                    let md5 = &searcher.target_list[idx as usize];
                    let target = searcher
                        .index
                        .get_signature_by_md5(md5)
                        .unwrap()
                        .expect("stored signature");
                    prepared.mins.intersection(&target.mins_as_set()).count() >= min_shared_kmers
                })
                .collect();
            assert_eq!(found, expected, "min_shared_kmers = {min_shared_kmers}");
            n_candidates.push(found.len());
        }
        println!("candidates at min_shared_kmers 1, 2, 3: {n_candidates:?}");
        // 22, 18 and 17 are the BCL2 query's candidate counts against the test FASTA. Print
        // them with `cargo test --no-default-features --lib
        // test_candidate_targets_match_signature_intersections -- --nocapture`. The loop above
        // checks each count against a brute-force intersection of the stored signatures. Change
        // these numbers only if the test FASTA or the BCL2 query changes.
        assert_eq!(n_candidates, vec![22, 18, 17]);
        Ok(())
    }

    /// `max_shared_kmer_pvalue` is checked before any target is read, from protein ID list
    /// counts and per-target hash counts. It must keep exactly the pairs whose whole-protein
    /// Poisson tail, computed afterwards from each kept result's shared k-mer count and
    /// expectation, is at or below the cutoff. BCL2 (k=15, hp_lehninger2) against every protein in the test FASTA.
    #[test]
    fn test_max_shared_kmer_pvalue_matches_query_pvalue() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let target_index = ProteomeIndex::new(temp_dir.path(), 15, 1, "hp_lehninger2", true)?;
        target_index.process_fasta(TEST_FASTA_GZ, 0, DEFAULT_BATCH_SIZE)?;
        let searcher = ProteinSearcher::new(target_index)?;
        let query = sketch_first_record(TEST_BLC2_FASTA, 15, "hp_lehninger2");
        let everything = searcher.search_one(&query, &SearchFilters::default(), 1);

        let mut n_kept = Vec::new();
        for cutoff in [1e-1, 1e-3, 1e-6] {
            let filters =
                SearchFilters { max_shared_kmer_pvalue: Some(cutoff), ..SearchFilters::default() };
            let mut kept: Vec<String> = searcher
                .search_one(&query, &filters, 1)
                .into_iter()
                .map(|r| r.target_md5)
                .collect();
            kept.sort();
            let mut expected: Vec<String> = everything
                .iter()
                .filter(|r| {
                    let tail = poisson_survival(
                        r.n_intersecting_hashes as u32,
                        r.query_expected_shared_kmers,
                    );
                    tail <= cutoff
                })
                .map(|r| r.target_md5.clone())
                .collect();
            expected.sort();
            assert_eq!(kept, expected, "cutoff {cutoff}");
            n_kept.push(kept.len());
        }
        println!("pairs: {} of which kept at 1e-1, 1e-3, 1e-6: {n_kept:?}", everything.len());
        assert_eq!((everything.len(), n_kept), (21, vec![2, 1, 1]));
        Ok(())
    }

    /// `max_kmer_targets` drops a target whose shared k-mers are all common. With a cap of 0
    /// every k-mer is common, so nothing is left; with no cap, and with a cap no protein ID list
    /// can exceed, the candidates are the same.
    #[test]
    fn test_max_kmer_targets_needs_one_rare_shared_kmer() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let target_index = ProteomeIndex::new(temp_dir.path(), 15, 1, "hp_lehninger2", true)?;
        target_index.process_fasta(TEST_FASTA_GZ, 0, DEFAULT_BATCH_SIZE)?;
        let searcher = ProteinSearcher::new(target_index)?;
        let query = sketch_first_record(TEST_BLC2_FASTA, 15, "hp_lehninger2");
        let prepared = searcher.prepare_query(&query);
        let candidates = |cap| {
            let filters = SearchFilters { max_kmer_targets: cap, ..SearchFilters::default() };
            let mut found = searcher.candidate_targets(&prepared, &filters);
            found.sort_unstable();
            found
        };

        assert_eq!(candidates(Some(0)), Vec::<u32>::new());
        // A cap of 1 keeps only targets sharing a k-mer that no other protein holds.
        println!("candidates with a cap of 1: {}", candidates(Some(1)).len());
        // One target holds a k-mer that no other test protein has. Print the count with
        // `cargo test --no-default-features --lib test_max_kmer_targets_needs_one_rare_shared_kmer
        // -- --nocapture`. It changes only if the test FASTA or the BCL2 query does.
        assert_eq!(candidates(Some(1)).len(), 1);
        assert_eq!(candidates(Some(searcher.target_list.len())), candidates(None));
        Ok(())
    }

    /// `max_evalue` keeps a pair when its lowest region E-value is at or below the cap.
    /// CED-9 against BCL2 at k=15, hp_lehninger2: the pair is kept at a cap equal to its
    /// lowest `region_evalue` and dropped just below it.
    #[test]
    fn test_max_evalue_cuts_on_the_lowest_region_evalue() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let target_index_path = temp_dir.path().join("target_index");
        let target_index = ProteomeIndex::new(&target_index_path, 15, 1, "hp_lehninger2", true)?;
        target_index.process_fasta(TEST_FASTA_GZ, 0, DEFAULT_BATCH_SIZE)?;
        let searcher = ProteinSearcher::new(target_index)?;

        let query_index_path = temp_dir.path().join("query_index");
        let query_index = ProteomeIndex::new(&query_index_path, 15, 1, "hp_lehninger2", true)?;
        query_index.process_fasta(TEST_CED9_FASTA, 0, DEFAULT_BATCH_SIZE)?;
        query_index.load_state()?;
        let query_signatures: Vec<_> =
            query_index.get_signatures().iter().map(|entry| entry.value().clone()).collect();

        let bcl2_best = |results: &[SearchResult]| {
            results.iter().find(|r| r.target_name.contains("BCL2_HUMAN")).and_then(|r| {
                r.matched_regions
                    .iter()
                    .filter(|m| m.evalue.is_some())
                    .min_by(|a, b| a.evalue.unwrap().total_cmp(&b.evalue.unwrap()))
                    .map(|m| (m.evalue.unwrap(), m.evalue_source))
            })
        };
        let everything = searcher.search(&query_signatures, &SearchFilters::default())?;
        let (best, source) = bcl2_best(&everything).expect("CED-9 finds BCL2 with an E-value");
        println!("CED-9 vs BCL2 lowest region_evalue: {best:?} from {source:?}");
        // This throwaway index has no Karlin-Altschul fit, so the E-value is the run E-value
        // times the step factor. Print it with `cargo test --no-default-features --lib
        // test_max_evalue_cuts -- --nocapture`; it changes only if the fixtures, k or the
        // run E-value do.
        assert_eq!(source, Some(EvalueSource::RunStep));
        // ln and powf may differ in the last bit between platforms, so compare to 1e-12.
        assert_relative_eq!(best, 4.45414370760387, max_relative = 1e-12);

        let at = SearchFilters { max_evalue: best, ..SearchFilters::default() };
        assert!(bcl2_best(&searcher.search(&query_signatures, &at)?).is_some(), "kept at the cap");
        let below = SearchFilters { max_evalue: best * (1.0 - 1e-9), ..SearchFilters::default() };
        assert!(bcl2_best(&searcher.search(&query_signatures, &below)?).is_none(), "dropped below");
        Ok(())
    }

    /// `ProteinSearcher::new()` (used by most tests) reads the cache the index just finalized,
    /// so `search_one()` always takes its "Path 1" branch. Only `ProteinSearcher::load()` (the
    /// fast path used by the real CLI, backed by an on-demand `sig_cache`) exercises Path 3
    /// (first RocksDB load of a target) and Path 2 (sig_cache hit on a later query that shares
    /// that target). Two queries against the same small target database, both known to match
    /// entries in it, should touch at least one common target twice.
    #[rstest]
    fn test_search_one_sig_cache_paths(
        bcl2_sketch_k12: ProteinSketch,
        ced9_sketch_k12: ProteinSketch,
    ) -> Result<()> {
        let temp_dir = TempDir::new()?;
        let target_index_path = temp_dir.path().join("target_index");
        let target_index = ProteomeIndex::new(&target_index_path, 12, 1, "hp_lehninger2", false)?;
        target_index.process_fasta(TEST_FASTA_GZ, DEFAULT_PROGRESS_INTERVAL, DEFAULT_BATCH_SIZE)?;
        target_index.save_state()?;
        drop(target_index);

        // ProteinSearcher::load() takes the fast path: no signatures loaded up front, so
        // search_one() must go through sig_cache (Path 2/3), never Path 1.
        let searcher = ProteinSearcher::load(&target_index_path)?;
        let query_signatures = vec![bcl2_sketch_k12, ced9_sketch_k12];
        let results = searcher.search(&query_signatures, &SearchFilters::default())?;
        assert!(!results.is_empty(), "BCL2/CED9 queries should match this BCL2-family database");

        // At least one target must be shared by both queries' candidate sets - otherwise Path 2
        // (sig_cache hit) is never exercised, and this test would pass without covering it.
        let bcl2_targets: std::collections::HashSet<_> = results
            .iter()
            .filter(|r| r.query_name.contains("BCL2"))
            .map(|r| r.target_md5.clone())
            .collect();
        let ced9_targets: std::collections::HashSet<_> = results
            .iter()
            .filter(|r| r.query_name.contains("CED9"))
            .map(|r| r.target_md5.clone())
            .collect();
        assert!(
            bcl2_targets.intersection(&ced9_targets).next().is_some(),
            "BCL2 and CED9 queries should share at least one matched target in this database"
        );

        Ok(())
    }

    /// Tests if the correct k-mer overlap region for a query-target pair is found
    // # BCL2 & Ced9 `hp` k-mer match via **`pphhphhphhhhhphhhhh`, yay!**
    //
    // This is awesome because it's evidence that the hp k-mer method can work! The k-mer sizes
    // that this works for are k ≤ 19, since this region is of length 19
    //
    // → Need to figure out how we can auto-detect the k-mer size necessary for a query protein.
    //
    // ```
    // Ced9 pr: …RTVGNAQTD**QCPMSYGRLIGLISFGGFV**AAKMMESVE…
    // Ced9 hp: …pphhphppp**pphhphhphhhhhphhhhh**hhphhpphp…
    //                    |||||||||||||||||||
    // BCL2 hp: …hhphhpphh**pphhphhphhhhhphhhhh**phpphppph…
    // BCL2 pr: …FATVVEELF**RDGVNWGRIVAFFEFGGVM**CVESVNREM…
    //
    // - RDG starts at 138-157
    // ```
    /// Helper function to assert that a matched region matches expected values
    ///
    /// WHY: This helper function eliminates code duplication in tests and makes assertions
    /// more readable. It's idiomatic Rust to extract common assertion logic into helper functions.
    fn assert_region_matches(region: &MatchedRegion, expected: &ExpectedMatchedRegion) {
        assert_eq!(region.subseq, expected.subseq);
        assert_eq!(region.moltype_seq, expected.moltype_seq);
        assert_eq!(region.target_subseq, expected.target_subseq);
        assert_eq!(region.start, expected.start);
        assert_eq!(region.end, expected.end);
        assert_eq!(region.target_start, expected.target_start);
        assert_eq!(region.target_end, expected.target_end);
    }

    #[rstest]
    #[case::k12(ced9_sketch_k12(), bcl2_sketch_k12(), MATCHED_REGIONS_K12)]
    #[case::k15(ced9_sketch_k15(), bcl2_sketch_k15(), MATCHED_REGIONS_K15)]
    fn test_find_matched_regions(
        #[case] query_sketch: ProteinSketch,
        #[case] target_sketch: ProteinSketch,
        #[case] expected: ExpectedMatchedRegions,
    ) -> Result<()> {
        // Calculate intersection for find_matched_regions using the new intersect() method
        // WHY: We use a standalone function that doesn't require a searcher/index, making tests
        // simpler and more focused. This is idiomatic Rust - functions that don't need state
        // should be standalone.
        let intersection = query_sketch.intersect(&target_sketch);

        // Find matched regions using the standalone function
        let matched_regions = find_matched_regions(&query_sketch, &target_sketch, &intersection);

        // Verify total number of regions
        assert_eq!(
            matched_regions.len(),
            expected.total_regions,
            "Should find {} matched regions",
            expected.total_regions
        );

        // Verify first region
        assert_region_matches(&matched_regions[0], &expected.first);

        // Verify last region
        assert_region_matches(&matched_regions[matched_regions.len() - 1], &expected.last);

        // Verify landmark region if specified
        if let Some(landmark) = &expected.landmark {
            let found = matched_regions
                .iter()
                .find(|r| r.subseq == landmark.subseq)
                .expect("Should find landmark region");
            assert_region_matches(found, landmark);
        }

        Ok(())
    }

    /// The HP pattern behind `one_flip_pair` and `one_deletion_pair`: 25 positions with no
    /// repeated 8-mer, so at k=8 the only shared k-mers between two copies sit on one
    /// diagonal.
    const HP_PATTERN: &str = "hpphhpphphphhppphhhppphhp";

    /// A protein whose Lehninger HP encoding is `pattern`. h-class residues cycle through
    /// AFILMV and p-class through DEKNQR, so two sketches built from the same pattern share
    /// their encoding but not their raw sequence.
    fn sketch_from_hp_pattern(name: &str, pattern: &str) -> ProteinSketch {
        let (h, p) = ("AFILMV".as_bytes(), "DEKNQR".as_bytes());
        let mut hi = 0usize;
        let mut pi = 0usize;
        let seq: String = pattern
            .bytes()
            .map(|c| {
                let r = if c == b'h' {
                    hi += 1;
                    h[hi % h.len()]
                } else {
                    pi += 1;
                    p[pi % p.len()]
                };
                r as char
            })
            .collect();
        ProteinSketch::from_protein_sequence(name, &seq, 8, 1, "hp").unwrap()
    }

    /// Two sequences whose HP encodings agree on 25 positions except one flip in the
    /// middle, so the exact runs are 0..12 and 13..25 on the main diagonal.
    fn one_flip_pair() -> (ProteinSketch, ProteinSketch) {
        let flipped = format!("{}p{}", &HP_PATTERN[..12], &HP_PATTERN[13..]);
        assert_eq!(&HP_PATTERN[12..13], "h", "position 12 is the h that gets flipped");
        (sketch_from_hp_pattern("q", HP_PATTERN), sketch_from_hp_pattern("t", &flipped))
    }

    /// Where a region sits and what it counts; the fields `extend_regions` and
    /// `chain_regions` promise to leave alone when they have nothing to work with.
    fn region_span(r: &MatchedRegion) -> (u32, u32, u32, u32, u32, u32) {
        (r.start, r.end, r.target_start, r.target_end, r.n_shared, r.n_mismatches)
    }

    /// The same pattern against itself with position 9 deleted from the target, so the
    /// exact runs are 0..9 on the main diagonal and 10..25 one diagonal over (target
    /// 9..24): one alignment with a one-residue indel in it. Position 9 is the one
    /// deletion that leaves no other shared 8-mer and lets neither run cross the gap.
    fn one_deletion_pair() -> (ProteinSketch, ProteinSketch) {
        let deleted = format!("{}{}", &HP_PATTERN[..9], &HP_PATTERN[10..]);
        (sketch_from_hp_pattern("q", HP_PATTERN), sketch_from_hp_pattern("t", &deleted))
    }

    fn extension(mismatch_penalty: f64, xdrop: f64) -> ExtensionParams {
        ExtensionParams {
            scoring: ExtensionScoring { mismatch_penalty, xdrop },
            ka: Some(KaParams { k: 0.1, r_database: 1.0 }),
            chain_max_gap: 0,
            chain_max_shift: 0,
        }
    }

    #[test]
    fn test_karlin_altschul_sum_p() {
        // r = 1 is the plain exponential tail.
        assert_relative_eq!(karlin_altschul_sum_p(3.0, 1), (-3.0f64).exp(), epsilon = 1e-12);
        // r = 2: e^-t t / (2! 1!).
        assert_relative_eq!(
            karlin_altschul_sum_p(4.0, 2),
            (-4.0f64).exp() * 4.0 / 2.0,
            epsilon = 1e-12
        );
        assert_eq!(karlin_altschul_sum_p(0.0, 2), 1.0);
        assert_eq!(karlin_altschul_sum_p(-1.0, 1), 1.0);
        assert!(karlin_altschul_sum_p(50.0, 3) < karlin_altschul_sum_p(20.0, 3));
        // The log form is what a chain keeps: it neither underflows nor exceeds 0.
        assert_relative_eq!(karlin_altschul_sum_ln_p(3.0, 1), -3.0, epsilon = 1e-12);
        assert_relative_eq!(
            karlin_altschul_sum_ln_p(0.5, 2),
            -0.5 + 0.5f64.ln() - 2f64.ln(),
            epsilon = 1e-12
        );
        assert!(karlin_altschul_sum_ln_p(0.001, 1) <= 0.0);
        assert_relative_eq!(
            karlin_altschul_sum_ln_p(2000.0, 2),
            -2000.0 + 2000f64.ln() - 2f64.ln(),
            epsilon = 1e-9
        );
        assert_eq!(karlin_altschul_sum_p(2000.0, 2), 0.0, "P itself underflows there");
    }

    /// B stands for D or N. Under sdm12 D and N are separate classes, so B agrees with
    /// both. Walking BBB against DDN with penalty 1 and give-up margin 2 keeps all three
    /// positions when B agrees with either reading, and none when only equal bytes agree.
    #[test]
    fn test_xdrop_walk_counts_an_ambiguous_residue_as_agreeing() {
        let q = crate::hash_functions::encode_by_alphabet("BBB", "sdm12").unwrap();
        let t = crate::hash_functions::encode_by_alphabet("DDN", "sdm12").unwrap();
        let params = extension(1.0, 2.0);
        let walk = |agree: &dyn Fn(u8, u8) -> bool| {
            xdrop_walk(q.as_bytes(), t.as_bytes(), (0..3).zip(0..3), params, &agree)
        };
        println!("{q} {t}");
        assert_eq!(walk(&residues_agree("sdm12")), 3);
        assert_eq!(walk(&|a, b| a == b), 0);
    }

    #[test]
    fn test_chain_regions_joins_one_diagonal_within_gap() {
        // Two exact seeds on one diagonal with a bad patch between them that a strict
        // extension will not cross; chaining joins them, a gap cap below the patch does not.
        let (q, t) = one_flip_pair();
        let intersection = q.intersect(&t);
        let exact = find_matched_regions(&q, &t, &intersection);
        assert_eq!(exact.len(), 2);
        let strict = ExtensionParams {
            scoring: ExtensionScoring { mismatch_penalty: 9.0, xdrop: 8.0 },
            ka: Some(KaParams { k: 0.03, r_database: 1.0 }),
            chain_max_gap: 5,
            chain_max_shift: 0,
        };
        let mut ext = extend_regions(exact.clone(), &q, &t, strict);
        assert_eq!(ext.len(), 2);
        // compare() sets each region's TF-IDF before chaining; the chain adds them up.
        (ext[0].tfidf, ext[1].tfidf) = (4.0, 6.0);
        let (qe, te) = (q.get_moltype_sequence().unwrap(), t.get_moltype_sequence().unwrap());
        let pair = ChainContext {
            q: qe.as_bytes(),
            t: te.as_bytes(),
            q_raw: q.get_raw_sequence(),
            t_raw: t.get_raw_sequence(),
            moltype: "hp",
            params: strict,
            k: 0.03,
            r_database: 1.0,
            ka_lambda: 0.5,
            m: 25.0,
            n_t: 25.0,
            n_targets: 100.0,
        };
        let chained = chain_regions(ext.clone(), &pair);
        assert_eq!(chained.len(), 1, "{chained:?}");
        let c = &chained[0];
        assert_eq!((c.start, c.end, c.target_start, c.target_end), (0, 25, 0, 25));
        assert_eq!(c.n_chained, 2);
        assert_eq!(c.n_shared, 10);
        assert_eq!(c.n_mismatches, 1);
        assert_eq!(c.length, 25);
        assert_eq!((c.tfidf, c.mean_idf), (10.0, 1.0));
        // Two members of 12 and 12 residues at lambda 0.5 against ln(K m n_t) = ln(0.03 x
        // 625): t = 2 (6 - 2.931) = 6.138, P = e^-t t / 2, E = 100 P, and the bits are
        // ln(m n_t) - ln P over ln 2.
        let t_sum = 2.0 * (0.5 * 12.0 - (0.03 * 25.0 * 25.0f64).ln());
        let p = (-t_sum).exp() * t_sum / 2.0;
        assert_relative_eq!(c.ka_evalue.unwrap(), p * 100.0, epsilon = 1e-12);
        assert_relative_eq!(
            c.ka_bits,
            (625f64.ln() - p.ln()) / std::f64::consts::LN_2,
            epsilon = 1e-12
        );
        let tight = ChainContext { params: ExtensionParams { chain_max_gap: 0, ..strict }, ..pair };
        let kept = chain_regions(ext.clone(), &tight);
        assert_eq!(kept.len(), 2);
        assert!(kept.iter().all(|r| r.n_chained == 1));
    }

    /// Chain `members` of `q` against `t`, both built from HP patterns, as `compare` would
    /// with lambda 2, K 0.1 and m = n_t = 25, so ln(K m n_t) = 4.135 and an exact run of 3
    /// or more residues has a positive normalised score. Each member is (query start,
    /// query end, target start, mismatches).
    fn chain_hp(
        t_pattern: &str,
        members: &[(u32, u32, u32, u32)],
        params: ExtensionParams,
    ) -> Vec<MatchedRegion> {
        chain_hp_pr_same(t_pattern, members, &[], params)
    }

    /// `chain_hp` with each member's `pr_same`, in member order; a member past the end of
    /// `pr_same` gets None, so it is scored at the pair's lambda.
    fn chain_hp_pr_same(
        t_pattern: &str,
        members: &[(u32, u32, u32, u32)],
        pr_same: &[Option<f64>],
        params: ExtensionParams,
    ) -> Vec<MatchedRegion> {
        chain_hp_ka(t_pattern, members, pr_same, &[], params)
    }

    /// `chain_hp_pr_same` with each member's own `ka_evalue`, in member order; a member
    /// past the end of `ka_evalue` gets None.
    fn chain_hp_ka(
        t_pattern: &str,
        members: &[(u32, u32, u32, u32)],
        pr_same: &[Option<f64>],
        ka_evalue: &[Option<f64>],
        params: ExtensionParams,
    ) -> Vec<MatchedRegion> {
        chain_hp_at_k(t_pattern, members, pr_same, ka_evalue, params, 0.1)
    }

    /// `chain_hp_ka` with the Karlin-Altschul K given; m = n_t = 25, so K m n_t = 625 K.
    fn chain_hp_at_k(
        t_pattern: &str,
        members: &[(u32, u32, u32, u32)],
        pr_same: &[Option<f64>],
        ka_evalue: &[Option<f64>],
        params: ExtensionParams,
        k: f64,
    ) -> Vec<MatchedRegion> {
        let q = sketch_from_hp_pattern("q", HP_PATTERN);
        let t = sketch_from_hp_pattern("t", t_pattern);
        let base = find_matched_regions(&q, &q, &q.intersect(&q)).remove(0);
        let regions = members
            .iter()
            .enumerate()
            .map(|(i, &(start, end, target_start, n_mismatches))| MatchedRegion {
                start,
                end,
                target_start,
                target_end: target_start + (end - start),
                length: end - start,
                n_mismatches,
                pr_same: pr_same.get(i).copied().flatten(),
                ka_evalue: ka_evalue.get(i).copied().flatten(),
                ..base.clone()
            })
            .collect();
        let (qe, te) = (q.get_moltype_sequence().unwrap(), t.get_moltype_sequence().unwrap());
        let pair = ChainContext {
            q: qe.as_bytes(),
            t: te.as_bytes(),
            q_raw: q.get_raw_sequence(),
            t_raw: t.get_raw_sequence(),
            moltype: "hp",
            params,
            k,
            r_database: 1.0,
            ka_lambda: 2.0,
            m: 25.0,
            n_t: 25.0,
            n_targets: 100.0,
        };
        chain_regions(regions, &pair)
    }

    #[test]
    fn test_chain_regions_scores_each_member_at_its_own_lambda() {
        // At mismatch penalty 1 the lambda is closed-form: u e^x + (1-u) e^-x = 1 has the
        // root e^x = (1-u)/u, so lambda = ln((1-u)/u). Members with pr_same 0.25 and 0.1
        // have lambda ln 3 and ln 9. Two exact runs on one diagonal, 12 and 8 residues, so
        // the raw scores are 12 and 8 and ln(K m n_t) = ln(0.1 * 25 * 25).
        let params = ExtensionParams { chain_max_gap: 5, ..extension(1.0, 8.0) };
        let members = [(0, 12, 0, 0), (14, 22, 14, 0)];
        let ln_kmn = (0.1f64 * 25.0 * 25.0).ln();
        let chained_e = |pr_same: &[Option<f64>]| {
            let out = chain_hp_pr_same(HP_PATTERN, &members, pr_same, params);
            assert_eq!(out.len(), 1, "{out:?}");
            assert_eq!(out[0].n_chained, 2);
            out[0].ka_evalue.unwrap()
        };
        let (l1, l2) = (3f64.ln(), 9f64.ln());
        let t_sum = (l1 * 12.0 - ln_kmn) + (l2 * 8.0 - ln_kmn);
        let by_hand = karlin_altschul_sum_ln_p(t_sum, 2).exp() * 100.0;
        assert_relative_eq!(chained_e(&[Some(0.25), Some(0.1)]), by_hand, max_relative = 1e-9);
        // With no pr_same the pair's lambda 2 scores both members, a different sum.
        let pair_sum = 2.0 * 12.0 - ln_kmn + 2.0 * 8.0 - ln_kmn;
        let at_pair = karlin_altschul_sum_ln_p(pair_sum, 2).exp() * 100.0;
        assert_relative_eq!(chained_e(&[]), at_pair, max_relative = 1e-9);
        assert!((by_hand / at_pair - 1.0).abs() > 0.1, "{by_hand} {at_pair}");
    }

    #[test]
    fn test_chain_regions_keeps_members_apart_when_one_beats_the_chain() {
        // Two exact runs on one diagonal, 12 and 8 residues, chain into one row. A chain
        // whose E-value is higher than its best member's own ka_evalue is not made, so
        // the members stay separate rows. A member's ka_evalue equal to the chain's does
        // not split it: the rule is a strict >.
        let params = ExtensionParams { chain_max_gap: 5, ..extension(2.0, 8.0) };
        let members = [(0, 12, 0, 0), (14, 22, 14, 0)];
        let run = |ka: &[Option<f64>]| chain_hp_ka(HP_PATTERN, &members, &[], ka, params);
        let unset = run(&[]);
        assert_eq!(unset.len(), 1, "{unset:?}");
        assert_eq!(unset[0].n_chained, 2);
        let chain_e = unset[0].ka_evalue.unwrap();

        // The first member alone has a lower E-value than the chain: two rows.
        let split = run(&[Some(chain_e / 2.0), Some(chain_e * 10.0)]);
        assert_eq!(split.len(), 2, "{split:?}");
        assert!(split.iter().all(|r| r.n_chained == 1));
        assert_eq!(split[0].ka_evalue, Some(chain_e / 2.0));

        // Both members above the chain's E-value: one merged row.
        let merged = run(&[Some(chain_e * 2.0), Some(chain_e * 10.0)]);
        assert_eq!(merged.len(), 1, "{merged:?}");
        assert_eq!(merged[0].n_chained, 2);
        assert_eq!(merged[0].ka_evalue, Some(chain_e));

        // The best member exactly at the chain's E-value: still one merged row.
        let equal = run(&[Some(chain_e * 10.0), Some(chain_e)]);
        assert_eq!(equal.len(), 1, "{equal:?}");
        assert_eq!(equal[0].n_chained, 2);
    }

    #[test]
    fn test_chain_regions_drops_a_weak_end_member_and_chains_the_rest() {
        // Three exact runs on one diagonal: W (3 residues), S (8) and M (4). At K = 0.584,
        // lambda 2 and m = n_t = 25, ln(K m n_t) = ln(365) = 5.90, so their normalised
        // scores are 2 x 3 - 5.90 = 0.10, 10.10 and 2.10, and each one's E-value alone is
        // 100 e^-x (N = 100 targets): 90.5, 0.0041 and 12.2. All three chained would have
        // E = 0.0057, above S's 0.0041, so that chain is not made. W, the end with the lower
        // score, is written on its own, and S and M are chained: E = 0.0031.
        let params = ExtensionParams { chain_max_gap: 5, ..extension(2.0, 8.0) };
        let members = [(0, 3, 0, 0), (4, 12, 4, 0), (13, 17, 13, 0)];
        let ln_kmn = (0.584f64 * 25.0 * 25.0).ln();
        let alone = |len: f64| Some((ln_kmn - 2.0 * len).exp() * 100.0);
        let ka = [alone(3.0), alone(8.0), alone(4.0)];
        let out = chain_hp_at_k(HP_PATTERN, &members, &[], &ka, params, 0.584);
        let spans: Vec<_> = out.iter().map(|r| (r.start, r.end, r.n_chained)).collect();
        assert_eq!(spans, [(0, 3, 1), (4, 17, 2)]);
        let t_sm = 2.0 * 8.0 + 2.0 * 4.0 - 2.0 * ln_kmn;
        let expected = karlin_altschul_sum_ln_p(t_sm, 2).exp() * 100.0;
        assert_relative_eq!(out[1].ka_evalue.unwrap(), expected, max_relative = 1e-12);
        assert!(expected < ka[1].unwrap(), "{expected} {:?}", ka[1]);
    }

    #[test]
    fn test_chain_regions_lets_the_closing_region_join_after_a_weak_end_is_dropped() {
        // Positions 6 and 12 deleted from the target: exact runs W (query 3-6, 3 residues) on
        // diagonal 0, S1 (7-12, 5 residues) on -1 and S2 (13-18, 5 residues) on -2. At
        // --chain-max-shift 1, W and S1 chain, and S2, two diagonals from W, closes that
        // chain. At K = 0.584, lambda 2 and m = n_t = 25, ln(K m n_t) = ln(365) = 5.90, so
        // the normalised scores are 0.10, 4.10 and 4.10, and the E-values alone 100 e^-x
        // (N = 100 targets): 90.5, 1.66 and 1.66. W and S1 chained would have E = 3.15, above
        // S1's 1.66, so W is written on its own. S1 goes back ahead of S2, which is one
        // diagonal from it, and the two chain: E = 0.11.
        let t = format!("{}{}{}", &HP_PATTERN[..6], &HP_PATTERN[7..12], &HP_PATTERN[13..]);
        let params =
            ExtensionParams { chain_max_gap: 2, chain_max_shift: 1, ..extension(2.0, 8.0) };
        let members = [(3, 6, 3, 0), (7, 12, 6, 0), (13, 18, 11, 0)];
        let ln_kmn = (0.584f64 * 25.0 * 25.0).ln();
        let alone = |len: f64| Some((ln_kmn - 2.0 * len).exp() * 100.0);
        let ka = [alone(3.0), alone(5.0), alone(5.0)];
        let t_w_s1 = (2.0 * 3.0 - ln_kmn) + (2.0 * 5.0 - ln_kmn);
        let e_w_s1 = karlin_altschul_sum_ln_p(t_w_s1, 2).exp() * 100.0;
        assert!(e_w_s1 > ka[1].unwrap(), "{e_w_s1} {:?}", ka[1]);
        let out = chain_hp_at_k(&t, &members, &[], &ka, params, 0.584);
        let spans: Vec<_> = out.iter().map(|r| (r.start, r.end, r.n_chained)).collect();
        assert_eq!(spans, [(3, 6, 1), (7, 18, 2)]);
        let t_s1_s2 = 2.0 * (2.0 * 5.0 - ln_kmn);
        let expected = karlin_altschul_sum_ln_p(t_s1_s2, 2).exp() * 100.0;
        assert_relative_eq!(out[1].ka_evalue.unwrap(), expected, max_relative = 1e-12);
        assert_relative_eq!(expected, 0.1125, max_relative = 1e-3);
    }

    #[test]
    fn test_chain_regions_sums_mismatches_when_a_middle_member_shifts() {
        // Position 8 deleted from the target and a p inserted at 15: exact runs on
        // diagonals 0, -1 and 0. First and last share a diagonal, but a recount over the
        // span would compare the middle run one residue off and count mismatches that
        // are not there. The members' own counts, all 0, are summed instead.
        let t = format!("{}{}p{}", &HP_PATTERN[..8], &HP_PATTERN[9..16], &HP_PATTERN[16..]);
        let params =
            ExtensionParams { chain_max_gap: 2, chain_max_shift: 1, ..extension(2.0, 8.0) };
        let chained = chain_hp(&t, &[(0, 8, 0, 0), (9, 16, 8, 0), (16, 25, 16, 0)], params);
        assert_eq!(chained.len(), 1, "{chained:?}");
        assert_eq!((chained[0].n_chained, chained[0].n_mismatches), (3, 0));
    }

    #[test]
    fn test_chain_regions_leaves_out_a_member_with_no_score() {
        // Two exact runs on one diagonal, 12 and 2 residues. The short one scores
        // 2 x 2 - 4.135 < 0, so adding it would lower the chain's sum below the long run's
        // score alone. It stays its own row and the long run keeps its own E-value.
        let params = ExtensionParams { chain_max_gap: 5, ..extension(2.0, 8.0) };
        let out = chain_hp(HP_PATTERN, &[(0, 12, 0, 0), (14, 16, 14, 0)], params);
        assert_eq!(out.len(), 2, "{out:?}");
        assert!(out.iter().all(|r| r.n_chained == 1));
        assert_eq!(((out[0].start, out[0].end), (out[1].start, out[1].end)), ((0, 12), (14, 16)));
    }

    #[test]
    fn test_chain_regions_leaves_out_a_member_with_no_lambda() {
        // Two exact runs on one diagonal, 12 and 8 residues. The second has Pr(same) 0.9,
        // above 2/(1 + 2) at mismatch penalty 2, so it has no positive lambda and no
        // Karlin-Altschul E-value; its row is written with the run-step E-value. At K = 0.001,
        // K m n_t = 0.001 x 25 x 25 = 0.625, so its normalised score -ln(0.625) = 0.47 is
        // positive, yet it must not join: the chain rule could not compare its E-value.
        let params = ExtensionParams { chain_max_gap: 5, ..extension(2.0, 8.0) };
        let members = [(0, 12, 0, 0), (14, 22, 14, 0)];
        let out = chain_hp_at_k(HP_PATTERN, &members, &[None, Some(0.9)], &[], params, 0.001);
        assert_eq!(out.len(), 2, "{out:?}");
        assert!(out.iter().all(|r| r.n_chained == 1));
        // The same two runs chain when the second's Pr(same) is 0.5, which gives a positive
        // lambda.
        let out = chain_hp_at_k(HP_PATTERN, &members, &[None, Some(0.5)], &[], params, 0.001);
        assert_eq!(out.len(), 1, "{out:?}");
        assert_eq!(out[0].n_chained, 2);
    }

    #[test]
    fn test_chain_regions_caps_the_net_shift_from_the_first_member() {
        // Positions 6, 12 and 18 deleted from the target: exact runs on diagonals 0, -1,
        // -2 and -3, one residue apart on the query. Each step is one diagonal, but at
        // --chain-max-shift 1 a chain may not drift more than one diagonal from its first
        // member, so the four runs make two chains of two.
        let t = format!(
            "{}{}{}{}",
            &HP_PATTERN[..6],
            &HP_PATTERN[7..12],
            &HP_PATTERN[13..18],
            &HP_PATTERN[19..]
        );
        let params =
            ExtensionParams { chain_max_gap: 2, chain_max_shift: 1, ..extension(2.0, 8.0) };
        let members = [(0, 6, 0, 0), (7, 12, 6, 0), (13, 18, 11, 0), (19, 25, 16, 0)];
        let out = chain_hp(&t, &members, params);
        let spans: Vec<_> = out
            .iter()
            .map(|r| (r.start, r.end, r.target_start, r.target_end, r.n_chained))
            .collect();
        assert_eq!(spans, [(0, 12, 0, 11, 2), (13, 25, 11, 22, 2)]);
    }

    #[test]
    fn test_chain_regions_spans_a_one_residue_deletion() {
        // Two exact runs on neighbouring diagonals: one alignment with a one-residue indel.
        let (q, t) = one_deletion_pair();
        let exact = find_matched_regions(&q, &t, &q.intersect(&t));
        assert_eq!(exact.len(), 2, "{exact:?}");
        assert_eq!(region_span(&exact[0]), (0, 9, 0, 9, 2, 0));
        assert_eq!(region_span(&exact[1]), (10, 25, 9, 24, 8, 0));
        let params = ExtensionParams {
            scoring: ExtensionScoring { mismatch_penalty: 9.0, xdrop: 8.0 },
            ka: Some(KaParams { k: 0.03, r_database: 1.0 }),
            chain_max_gap: 5,
            chain_max_shift: 1,
        };
        let (qe, te) = (q.get_moltype_sequence().unwrap(), t.get_moltype_sequence().unwrap());
        let chain = |params: ExtensionParams| {
            let pair = ChainContext {
                q: qe.as_bytes(),
                t: te.as_bytes(),
                q_raw: q.get_raw_sequence(),
                t_raw: t.get_raw_sequence(),
                moltype: "hp",
                params,
                k: 0.03,
                r_database: 1.0,
                ka_lambda: 0.5,
                m: 25.0,
                n_t: 24.0,
                n_targets: 100.0,
            };
            chain_regions(exact.clone(), &pair)
        };
        let chained = chain(params);
        assert_eq!(chained.len(), 1, "{chained:?}");
        let c = &chained[0];
        // The query span is one residue longer than the target span, so the mismatches are
        // the members' own, summed: none. The raw spans run to each sequence's own end.
        assert_eq!(region_span(c), (0, 25, 0, 24, 10, 0));
        assert_eq!((c.n_chained, c.length), (2, 25));
        assert_eq!(c.subseq, q.get_raw_sequence().unwrap());
        assert_eq!(c.target_subseq, t.get_raw_sequence().unwrap());
        assert_eq!(c.moltype_seq, te);
        // Karlin-Altschul sum statistic for two members: each contributes lambda S - ln(K m
        // n_t) with S its run length (no mismatches), and P(T >= t) = e^-t t / 2 for r = 2.
        let t_sum = 0.5 * (9.0 + 15.0) - 2.0 * (0.03 * 25.0 * 24.0f64).ln();
        let p = (-t_sum).exp() * t_sum / 2.0;
        assert_relative_eq!(c.ka_evalue.unwrap(), p * 100.0, epsilon = 1e-12);
        assert_relative_eq!(c.ka_evalue.unwrap(), 0.619_041_406_804_322, epsilon = 1e-12);
        // Bits put the search size back: ln(m n_t) - ln P, in bits.
        assert_relative_eq!(
            c.ka_bits,
            ((25.0 * 24.0f64).ln() - p.ln()) / std::f64::consts::LN_2,
            epsilon = 1e-12
        );
        // Held to one diagonal, the two runs stay apart.
        let same_diagonal = chain(ExtensionParams { chain_max_shift: 0, ..params });
        assert_eq!(same_diagonal.len(), 2);
        assert!(same_diagonal.iter().all(|r| r.n_chained == 1));
    }

    /// A searcher over one target, the flipped half of `one_flip_pair`, at hp k=8.
    fn searcher_on_flipped_target(dir: &TempDir) -> Result<ProteinSearcher> {
        let (_, t) = one_flip_pair();
        let fasta = dir.path().join("target.fasta");
        std::fs::write(&fasta, format!(">t\n{}\n", t.get_raw_sequence().unwrap()))?;
        let index = ProteomeIndex::new(dir.path().join("index"), 8, 1, "hp", true)?;
        index.process_fasta(&fasta, 0, DEFAULT_BATCH_SIZE)?;
        Ok(ProteinSearcher::new(index)?)
    }

    #[test]
    fn test_search_chains_regions_when_asked() -> Result<()> {
        // Through the searcher: a penalty the give-up margin cannot absorb keeps the two seeds
        // apart, and chaining joins them into one region with the sum statistic's E-value.
        let dir = TempDir::new()?;
        let mut searcher = searcher_on_flipped_target(&dir)?;
        // pr_same from the whole proteins, so both members have the lambda worked out below.
        searcher.set_pr_same_scope(PrSameScope::Pair)?;
        let (q, _) = one_flip_pair();
        let strict = ExtensionParams {
            scoring: ExtensionScoring { mismatch_penalty: 9.0, xdrop: 8.0 },
            ka: Some(KaParams { k: 0.03, r_database: 1.0 }),
            chain_max_gap: 0,
            chain_max_shift: 0,
        };
        searcher.set_extension(Some(strict));
        let apart = searcher.search(std::slice::from_ref(&q), &SearchFilters::default())?;
        assert_eq!(apart.len(), 1);
        let spans: Vec<_> = apart[0].matched_regions.iter().map(region_span).collect();
        assert_eq!(spans, vec![(0, 12, 0, 12, 5, 0), (13, 25, 13, 25, 5, 0)]);
        assert!(apart[0].matched_regions.iter().all(|r| r.n_chained == 1));

        searcher.set_extension(Some(ExtensionParams { chain_max_gap: 5, ..strict }));
        let chained = searcher.search(std::slice::from_ref(&q), &SearchFilters::default())?;
        assert_eq!(chained.len(), 1);
        let regions = &chained[0].matched_regions;
        assert_eq!(regions.len(), 1, "{regions:?}");
        let c = &regions[0];
        assert_eq!(region_span(c), (0, 25, 0, 25, 10, 1));
        assert_eq!((c.n_chained, c.length), (2, 25));
        // The query is 12 h and 13 p, the target 11 h and 14 p, so a = (12*11 + 13*14)/625;
        // both members score 12 against ln(K m n_t) = ln(0.03 * 25 * 25); one target.
        let lambda = karlin_altschul_lambda(314.0 / 625.0, 9.0);
        let t_sum = 2.0 * (lambda * 12.0 - (0.03 * 25.0 * 25.0f64).ln());
        let p = (-t_sum).exp() * t_sum / 2.0;
        assert_relative_eq!(c.ka_evalue.unwrap(), p, epsilon = 1e-12);
        assert_relative_eq!(c.ka_evalue.unwrap(), 0.000_128_092_796_225_336_54, epsilon = 1e-12);
        assert_relative_eq!(
            c.ka_bits,
            (625f64.ln() - p.ln()) / std::f64::consts::LN_2,
            epsilon = 1e-12
        );
        Ok(())
    }

    #[test]
    fn test_search_counts_pr_same_again_over_a_chains_span() -> Result<()> {
        // Same search as above at the Region scope. The chain's pr_same is counted over its
        // 25-residue span, which holds the gap's positions neither member had.
        let dir = TempDir::new()?;
        let mut searcher = searcher_on_flipped_target(&dir)?;
        searcher.set_pr_same_scope(PrSameScope::Region)?;
        let (q, t) = one_flip_pair();
        searcher.set_extension(Some(ExtensionParams {
            scoring: ExtensionScoring { mismatch_penalty: 9.0, xdrop: 8.0 },
            ka: Some(KaParams { k: 0.03, r_database: 1.0 }),
            chain_max_gap: 5,
            chain_max_shift: 0,
        }));
        let found = searcher.search(std::slice::from_ref(&q), &SearchFilters::default())?;
        let regions = &found[0].matched_regions;
        assert_eq!(regions.len(), 1, "{regions:?}");
        let chain = &regions[0];
        assert_eq!((chain.start, chain.end, chain.n_chained), (0, 25, 2));
        let (q_seq, t_seq) = (class_sequence(&q).unwrap(), class_sequence(&t).unwrap());
        let (q_comp, t_comp) = (class_composition(q_seq), class_composition(t_seq));
        let pr_same = match_probability(&q_comp, &t_comp);
        let mut agree_shares = [0.0; 256];
        for (c, share) in agree_shares.iter_mut().enumerate() {
            *share = q_comp[c] * t_comp[c] / pr_same;
        }
        let classes = PairClasses { pr_same, agree_shares, n_classes: 2, overlap: 1.0 };
        let by_hand = region_pr_same(q_seq, t_seq, chain, &classes).unwrap();
        assert_relative_eq!(chain.pr_same.unwrap(), by_hand, epsilon = 1e-12);
        // RegionScaled: the same value times the two compositions' overlap.
        let overlap =
            q_comp.iter().zip(&t_comp).map(|(&p, &q)| (p * q).sqrt()).sum::<f64>().powi(2);
        searcher.set_pr_same_scope(PrSameScope::RegionScaled)?;
        let scaled = searcher.search(std::slice::from_ref(&q), &SearchFilters::default())?;
        assert_relative_eq!(overlap, 0.9983896773119376, epsilon = 1e-12);
        // 0.5011135960740905 x 0.9983896773119376
        assert_relative_eq!(
            scaled[0].matched_regions[0].pr_same.unwrap(),
            0.5003066414810358,
            epsilon = 1e-12
        );
        // RegionLengthScaled: the overlap raised to the whole proteins' share of the counts.
        searcher.set_pr_same_scope(PrSameScope::RegionLengthScaled)?;
        let length_scaled = searcher.search(std::slice::from_ref(&q), &SearchFilters::default())?;
        let (_, protein_share) =
            region_pr_same_and_protein_share(q_seq, t_seq, chain, &classes).unwrap();
        // 24 agreeing positions and 4 pseudo-counts.
        assert_relative_eq!(protein_share, 4.0 / 28.0, epsilon = 1e-12);
        // 0.5011135960740905 x 0.9983896773119376^(4 / 28)
        assert_relative_eq!(
            length_scaled[0].matched_regions[0].pr_same.unwrap(),
            0.500998237208501,
            epsilon = 1e-12
        );
        // RegionDatabase: the region's counts with the one target's composition, counted
        // while the index was built, on both sides.
        searcher.set_pr_same_scope(PrSameScope::RegionDatabase)?;
        assert!(searcher.has_database_composition());
        let with = searcher.search(std::slice::from_ref(&q), &SearchFilters::default())?;
        let database = database_classes(&t_comp, "hp_lehninger2").unwrap();
        let by_hand = region_pr_same(q_seq, t_seq, chain, &database).unwrap();
        let from_database = with[0].matched_regions[0].pr_same.unwrap();
        assert_relative_eq!(from_database, by_hand, epsilon = 1e-12);
        assert_relative_eq!(from_database, 0.5013918218868546, epsilon = 1e-12);
        Ok(())
    }

    #[test]
    fn test_karlin_altschul_lambda() {
        // u e^x + (1-u) e^(-2x) = 1 at u = 0.5: with y = e^x this is y^3 - 2y^2 + 1 = 0,
        // whose root above 1 is the golden ratio, so x = ln(golden ratio).
        let lam = karlin_altschul_lambda(0.5, 2.0);
        assert_relative_eq!(lam, ((1.0 + 5f64.sqrt()) / 2.0).ln(), epsilon = 1e-9);
        // No positive root once agreement is expected: u >= penalty / (1 + penalty).
        assert_eq!(karlin_altschul_lambda(2.0 / 3.0, 2.0), 0.0);
        assert_eq!(karlin_altschul_lambda(0.9, 2.0), 0.0);
        // Rarer agreement, larger lambda.
        assert!(karlin_altschul_lambda(0.3, 2.0) > lam);
        // The root satisfies the equation for a 20-letter-like composition too.
        let match_prob = 0.06;
        let l = karlin_altschul_lambda(match_prob, 1.0);
        assert_relative_eq!(
            match_prob * l.exp() + (1.0 - match_prob) * (-l).exp(),
            1.0,
            epsilon = 1e-9
        );
    }

    /// `database_classes` spreads the pseudo-counts over the alphabet's classes, not the
    /// letters seen in the database. One `X` per 100 residues of an HP database leaves the
    /// class count at the alphabet's 2, so the pseudo-count weight stays 4 and not 6, and
    /// protein20 gets 20 even when the database shows only 3 letters.
    #[test]
    fn database_classes_counts_the_alphabets_classes_not_the_letters_seen() {
        let mut composition = [0.0; 256];
        composition[b'h' as usize] = 0.45;
        composition[b'p' as usize] = 0.54;
        composition[b'X' as usize] = 0.01;
        let n = |moltype: &str| database_classes(&composition, moltype).unwrap().n_classes;
        assert_eq!(n("hp_lehninger2"), 2);
        assert_eq!(n("hp"), 2);
        assert_eq!(n("protein20"), 20);
    }

    /// An index saved by kmerseek 0.5.1 has no class counts and no stored rule, so it is
    /// searched as `region`. `set_pr_same_scope` then refuses `RegionDatabase` with the
    /// command that counts them, leaving the searcher on `region`, and
    /// `ensure_database_composition` counts them by reading every target, and gets the
    /// counts the build makes: on the 25 test proteins under hp_lehninger2, 4,637
    /// hydrophobic of 9,288 residues (`test_class_counts_made_at_build_persist_and_skip_repeats`).
    #[test]
    fn test_ensure_database_composition_matches_the_build_count() -> Result<()> {
        let dir = TempDir::new()?;
        let index = ProteomeIndex::new(dir.path().join("t"), 10, 1, "hp_lehninger2", true)?;
        index.process_fasta(TEST_FASTA_GZ, 0, DEFAULT_BATCH_SIZE)?;
        index.drop_pr_same_rule()?;
        let mut searcher = ProteinSearcher::new(index)?;
        assert_eq!(searcher.pr_same_scope(), PrSameScope::Region);
        assert!(searcher.has_database_composition());
        let StoredComposition::Shares(at_build) = searcher.index.class_composition() else {
            panic!("no composition at build")
        };
        assert_eq!(at_build[b'h' as usize], 4637.0 / 9288.0);

        searcher.index.drop_class_counts()?;
        searcher.database_classes = None;
        assert_eq!(searcher.index.class_composition(), StoredComposition::Missing);
        let refused = searcher.set_pr_same_scope(PrSameScope::RegionDatabase).unwrap_err();
        let command = format!(
            "`kmerseek calibrate --target {} --ka-queries 0`",
            searcher.index.path().display()
        );
        assert!(refused.to_string().contains(&command), "{refused}");
        // A refused rule leaves the searcher on the rule the index is read as.
        assert_eq!(searcher.pr_same_scope(), PrSameScope::Region);

        searcher.ensure_database_composition()?;
        assert!(searcher.has_database_composition());
        assert_eq!(searcher.index.class_composition(), StoredComposition::Shares(at_build));
        searcher.set_pr_same_scope(PrSameScope::RegionDatabase)?;
        Ok(())
    }

    /// An index with no stored sequences has empty class counts, and `RegionDatabase` is
    /// refused with that reason, not with the command for an old index, which could not
    /// help.
    #[test]
    fn test_region_database_refused_on_an_index_without_sequences() -> Result<()> {
        let dir = TempDir::new()?;
        let index = ProteomeIndex::new(dir.path().join("t"), 10, 1, "hp_lehninger2", false)?;
        index.process_fasta(TEST_FASTA_GZ, 0, DEFAULT_BATCH_SIZE)?;
        let mut searcher = ProteinSearcher::new(index)?;
        searcher.ensure_database_composition()?;
        let refused = searcher.set_pr_same_scope(PrSameScope::RegionDatabase).unwrap_err();
        assert!(refused.to_string().contains("holds no sequences to count it from"), "{refused}");
        Ok(())
    }

    /// A Karlin-Altschul fit stored in the index is used only by a search that counts
    /// Pr(same) with the rule the index's fits were made with (`region` for an index that
    /// stores none). Under another rule it is skipped: with `--ka-queries 0` the search
    /// is left without a fit, and the reason names both rules.
    #[test]
    fn test_resolve_ka_uses_a_stored_fit_only_under_its_rule() -> Result<()> {
        let dir = TempDir::new()?;
        let index = ProteomeIndex::new(dir.path().join("t"), 10, 1, "hp_lehninger2", true)?;
        index.process_fasta(TEST_FASTA_GZ, 0, DEFAULT_BATCH_SIZE)?;
        // An index that stores no rule, as kmerseek 0.5.1 wrote it.
        index.drop_pr_same_rule()?;
        let scoring = ExtensionScoring { mismatch_penalty: 2.0, xdrop: 8.0 };
        index.put_ka_calibration(&KaCalibration::placeholder(scoring, 0.04), None)?;
        let mut searcher = ProteinSearcher::new(index)?;
        let settings = KaCalibrationSettings {
            scoring,
            null: DecoyNull::Database,
            reference: DecoyNull::default(),
            reference_shuffles: 1,
            n_queries: 0,
            seed: 1,
            area: KaArea::Residues,
        };
        assert_eq!(searcher.index_pr_same_rule(), Some(PrSameScope::Region));
        let (ka, _) = searcher.resolve_ka(None, settings)?;
        assert_eq!(ka.map(|ka| ka.k), Some(0.04));

        searcher.set_pr_same_scope(PrSameScope::RegionScaled)?;
        assert!(!searcher.stored_fits_apply());
        let (ka, source) = searcher.resolve_ka(None, settings)?;
        assert_eq!(ka, None);
        let KaSource::Unfitted(reason) = source else { panic!("{source}") };
        assert_eq!(
            reason,
            "the index's fit for mismatch penalty 2, give-up margin 8 was made with \
             --pr-same-from region, not region-scaled, and --ka-queries 0 forbids fitting \
             one now"
        );
        Ok(())
    }

    #[test]
    fn test_class_composition_match_probability() {
        let p = class_composition(b"hhpp");
        let q = class_composition(b"hhhp");
        assert_relative_eq!(match_probability(&p, &q), 0.5 * 0.75 + 0.5 * 0.25, epsilon = 1e-12);
    }

    #[test]
    fn test_extend_regions_bridges_one_flip() {
        let (q, t) = one_flip_pair();
        let intersection = q.intersect(&t);
        let exact = find_matched_regions(&q, &t, &intersection);
        // Exact runs stop at the flip: positions 0..12 and 13..25, five 8-mers each.
        assert_eq!(exact.len(), 2, "{exact:?}");
        assert_eq!((exact[0].start, exact[0].end, exact[0].n_shared), (0, 12, 5));
        assert_eq!((exact[1].start, exact[1].end, exact[1].n_shared), (13, 25, 5));
        assert!(exact.iter().all(|r| r.n_mismatches == 0));

        let extended = extend_regions(exact.clone(), &q, &t, extension(2.0, 8.0));
        assert_eq!(extended.len(), 1, "{extended:?}");
        let r = &extended[0];
        assert_eq!((r.start, r.end, r.target_start, r.target_end), (0, 25, 0, 25));
        assert_eq!(r.length, 25);
        assert_eq!(r.n_shared, 10, "shared k-mers are summed from the seeds, not recomputed");
        assert_eq!(r.n_mismatches, 1);
        assert_eq!(r.subseq.len(), 25);
        assert_eq!(r.target_subseq.len(), 25);
        assert_eq!(r.moltype_seq, t.get_moltype_sequence().unwrap());

        // A penalty larger than the give-up margin cannot cross the flip: the two seeds
        // stay apart, and nothing else changes about them.
        let kept = extend_regions(exact.clone(), &q, &t, extension(9.0, 8.0));
        assert_eq!(kept.len(), 2);
        for (a, b) in kept.iter().zip(&exact) {
            assert_eq!(
                (a.start, a.end, a.n_shared, a.n_mismatches),
                (b.start, b.end, b.n_shared, 0)
            );
        }

        // Penalty 0 is "off" and returns the regions untouched.
        let same = extend_regions(exact.clone(), &q, &t, extension(0.0, 8.0));
        assert_eq!(same.len(), exact.len());
    }

    /// `protein20` stores no encoded sequence, so extension has to walk the raw residues.
    ///
    /// Two 25-residue sequences that differ at position 12 only (k = 5):
    ///
    /// ```text
    /// query   ACDEFGHIKLMN P QRSTVWYADCFE
    ///         |||||||||||| x ||||||||||||
    /// target  ACDEFGHIKLMN W QRSTVWYADCFE
    ///         0..12       12  13..25
    /// ```
    ///
    /// The exact runs stop on each side of position 12; the extended region crosses it.
    #[test]
    fn test_extend_regions_crosses_a_mismatch_for_protein20() {
        let query = "ACDEFGHIKLMNPQRSTVWYADCFE";
        let target = "ACDEFGHIKLMNWQRSTVWYADCFE";
        let q = ProteinSketch::from_protein_sequence("q", query, 5, 1, "protein20").unwrap();
        let t = ProteinSketch::from_protein_sequence("t", target, 5, 1, "protein20").unwrap();
        assert!(q.get_moltype_sequence().is_none() && t.get_moltype_sequence().is_none());
        let exact = find_matched_regions(&q, &t, &q.intersect(&t));
        assert_eq!(exact.len(), 2, "{exact:?}");
        assert_eq!((exact[0].start, exact[0].end, exact[0].n_shared), (0, 12, 8));
        assert_eq!((exact[1].start, exact[1].end, exact[1].n_shared), (13, 25, 8));

        let extended = extend_regions(exact, &q, &t, extension(2.0, 8.0));
        assert_eq!(extended.len(), 1, "{extended:?}");
        let r = &extended[0];
        assert_eq!((r.start, r.end, r.target_start, r.target_end), (0, 25, 0, 25));
        assert_eq!((r.length, r.n_shared, r.n_mismatches), (25, 16, 1));
        assert_eq!((r.subseq.as_str(), r.target_subseq.as_str()), (query, target));
        assert_eq!(r.moltype_seq, "", "no encoded sequence is stored for protein20");
    }

    #[test]
    fn test_extend_and_chain_leave_regions_alone_without_sequences() {
        // A sketch built without stored sequences has nothing to walk along, so the seeds
        // come back as they were. One region alone has nothing to chain with either.
        let (q, t) = one_flip_pair();
        let exact = find_matched_regions(&q, &t, &q.intersect(&t));
        assert_eq!(exact.len(), 2);
        let bare = |name: &str, seq: &str| {
            let mut s = ProteinSketch::new(name, 8, 1, "hp").unwrap();
            s.add_protein(seq, false).unwrap();
            s
        };
        let bq = bare("q", q.get_raw_sequence().unwrap());
        let bt = bare("t", t.get_raw_sequence().unwrap());
        assert_eq!((bq.get_raw_sequence(), bq.get_moltype_sequence()), (None, None));
        assert_eq!(find_matched_regions(&bq, &bt, &bq.intersect(&bt)).len(), 0);
        let spans: Vec<_> = exact.iter().map(region_span).collect();
        let unextended = extend_regions(exact.clone(), &bq, &bt, extension(2.0, 8.0));
        assert_eq!(unextended.iter().map(region_span).collect::<Vec<_>>(), spans);
        let params = ExtensionParams { chain_max_gap: 5, ..extension(2.0, 8.0) };
        let (qe, te) = (q.get_moltype_sequence().unwrap(), t.get_moltype_sequence().unwrap());
        let chain = |regions: Vec<MatchedRegion>, raw: Option<(&str, &str)>| {
            let (q_raw, t_raw) = raw.map_or((None, None), |(a, b)| (Some(a), Some(b)));
            let pair = ChainContext {
                q: qe.as_bytes(),
                t: te.as_bytes(),
                q_raw,
                t_raw,
                moltype: "hp",
                params,
                k: 0.1,
                r_database: 1.0,
                ka_lambda: 0.5,
                m: 25.0,
                n_t: 25.0,
                n_targets: 100.0,
            };
            chain_regions(regions, &pair)
        };
        let unchained = chain(exact.clone(), None);
        assert_eq!(unchained.iter().map(region_span).collect::<Vec<_>>(), spans);
        let raw = Some((q.get_raw_sequence().unwrap(), t.get_raw_sequence().unwrap()));
        let alone = chain(exact[..1].to_vec(), raw);
        assert_eq!(alone.iter().map(region_span).collect::<Vec<_>>(), spans[..1]);
    }

    #[test]
    fn test_extend_regions_contains_seeds_on_real_pair() -> Result<()> {
        // CED9 vs BCL2 at hp k=12: every extended region must contain the seed it grew from,
        // stay on its diagonal, and count its mismatches correctly.
        let (ced9_name, ced9_sequence) = read_first_fasta_record(TEST_CED9_FASTA)?;
        let (bcl2_name, bcl2_sequence) = read_first_fasta_record(TEST_BLC2_FASTA)?;
        let q = ProteinSketch::from_protein_sequence(&ced9_name, &ced9_sequence, 12, 1, "hp")?;
        let t = ProteinSketch::from_protein_sequence(&bcl2_name, &bcl2_sequence, 12, 1, "hp")?;
        let intersection = q.intersect(&t);
        let exact = find_matched_regions(&q, &t, &intersection);
        assert!(!exact.is_empty());
        let extended = extend_regions(exact.clone(), &q, &t, extension(2.0, 8.0));
        assert!(!extended.is_empty());
        assert!(extended.len() <= exact.len());
        let (qe, te) = (
            q.get_moltype_sequence().unwrap().as_bytes(),
            t.get_moltype_sequence().unwrap().as_bytes(),
        );
        let mut seeds_covered = 0;
        for r in &extended {
            assert_eq!(r.length, r.end - r.start);
            assert_eq!(r.target_end - r.target_start, r.length);
            let recount = qe[r.start as usize..r.end as usize]
                .iter()
                .zip(&te[r.target_start as usize..r.target_end as usize])
                .filter(|(a, b)| a != b)
                .count() as u32;
            assert_eq!(r.n_mismatches, recount);
            let inside: Vec<_> = exact
                .iter()
                .filter(|s| {
                    s.target_start as i64 - s.start as i64 == r.target_start as i64 - r.start as i64
                        && s.start >= r.start
                        && s.end <= r.end
                })
                .collect();
            assert!(!inside.is_empty(), "extended region {r:?} contains no seed");
            assert_eq!(r.n_shared, inside.iter().map(|s| s.n_shared).sum::<u32>());
            seeds_covered += inside.len();
        }
        assert_eq!(seeds_covered, exact.len(), "every seed lands in exactly one extended region");
        let total_growth: u32 = extended.iter().map(|r| r.length).sum::<u32>();
        let total_seed: u32 = exact.iter().map(|r| r.length).sum::<u32>();
        assert!(total_growth >= total_seed);
        Ok(())
    }

    #[test]
    fn test_find_matched_regions_multiple() -> Result<()> {
        // 14 is the minimum k-mersize that finds multiple match regions from Delilah's analyses
        let ksize = 12;
        let scaled = 1;
        let moltype = "hp_lehninger2";

        // Read CED9 sequence from FASTA file
        let (ced9_name, ced9_sequence) = read_first_fasta_record(TEST_CED9_FASTA)?;

        // Read BCL2 sequence from FASTA file
        let (bcl2_name, bcl2_sequence) = read_first_fasta_record(TEST_BLC2_FASTA)?;

        // Create sketches using from_protein_sequence - this now handles everything:
        // minhash, kmer_infos, raw sequence, and encoded sequence storage
        // WHY: The enhanced from_protein_sequence method does all the heavy lifting,
        // making tests simple and avoiding boilerplate. This is idiomatic Rust - make
        // the common case easy by having the method do what users almost always need.
        let query_sketch = ProteinSketch::from_protein_sequence(
            &ced9_name,
            &ced9_sequence,
            ksize,
            scaled,
            moltype,
        )?;

        let target_sketch = ProteinSketch::from_protein_sequence(
            &bcl2_name,
            &bcl2_sequence,
            ksize,
            scaled,
            moltype,
        )?;

        // Calculate intersection for find_matched_regions using the new intersect() method
        // WHY: We use a standalone function that doesn't require a searcher/index, making tests
        // simpler and more focused. This is idiomatic Rust - functions that don't need state
        // should be standalone.
        let intersection = query_sketch.intersect(&target_sketch);

        // Find matched regions using the standalone function
        let matched_regions = find_matched_regions(&query_sketch, &target_sketch, &intersection);

        // Verify we found exactly 3 matches
        // assert_eq!(matched_regions.len(), 3, "Should find exactly 3 matches");
        assert_eq!(matched_regions.len(), 13, "Should find exactly 13 matches");

        let first_match = &matched_regions[0];
        // Positions 87-99 in CED9 (query) and 103-115 in BCL2 (target)
        assert_eq!(first_match.subseq, "FTHRIRQNGMEW");
        assert_eq!(first_match.moltype_seq, "hppphppphhph");
        assert_eq!(first_match.target_subseq, "FSRRYRRDFAEM");
        assert_eq!(first_match.start, 87, "First match query start should be 87");
        assert_eq!(first_match.end, 99, "First match query end should be 99");
        assert_eq!(first_match.target_start, 103, "First match target start should be 103");
        assert_eq!(first_match.target_end, 115, "First match target end should be 115");

        let last_match = &matched_regions[matched_regions.len() - 1];
        // Positions 267-280 in CED9 (query) and 200-213 in BCL2 (target)
        assert_eq!(last_match.subseq, "GVVVCGRMMFSLK");
        assert_eq!(last_match.moltype_seq, "hhhhphphhhphp");
        assert_eq!(last_match.target_subseq, "LYGPSMRPLFDFS");
        assert_eq!(last_match.start, 267, "Last match query start should be 267");
        assert_eq!(last_match.end, 280, "Last match query end should be 280");
        assert_eq!(last_match.target_start, 200, "Last match target start should be 200");
        assert_eq!(last_match.target_end, 213, "Last match target end should be 213");

        // Verify the expected match region at positions 162-181 in CED9 (query) and 138-157 in BCL2 (target)
        // Query subsequence: "QCPMSYGRLIGLISFGGFV"
        // Target subsequence: "RDGVNWGRIVAFFEFGGVM"
        // Moltype sequence: "pphhphhphhhhhphhhhh"
        // WHY: Since regions are now sorted by position (not length), we need to find
        // the specific region by its subsequence rather than assuming it's at index 0.
        let largest_match = matched_regions
            .iter()
            .find(|r| r.subseq == "QCPMSYGRLIGLISFGGFV")
            .expect("Should find the expected match region");
        assert_eq!(largest_match.subseq, "QCPMSYGRLIGLISFGGFV");
        assert_eq!(largest_match.moltype_seq, "pphhphhphhhhhphhhhh");
        assert_eq!(largest_match.target_subseq, "RDGVNWGRIVAFFEFGGVM");
        assert_eq!(largest_match.start, 162, "Largest match query start should be 162");
        assert_eq!(largest_match.end, 181, "Largest match query end should be 181");
        assert_eq!(largest_match.target_start, 138, "Largest match target start should be 138");
        assert_eq!(largest_match.target_end, 157, "Largest match target end should be 157");

        Ok(())
    }

    /// Test TF-IDF calculation
    #[test]
    fn test_tfidf_calculation() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let temp_path = temp_dir.path();

        // Create target FASTA with multiple sequences
        let target_fasta = temp_path.join("target.fasta");
        std::fs::write(&target_fasta, ">seq1\nATCGATCGATCGATCG\n>seq2\nGCTAGCTAGCTAGCTA")?;

        // Create target index
        let target_index_path = temp_path.join("target_index");
        let target_index = ProteomeIndex::new(&target_index_path, 10, 1, "hp_lehninger2", false)?;

        target_index.process_fasta(&target_fasta, DEFAULT_PROGRESS_INTERVAL, DEFAULT_BATCH_SIZE)?;

        // Create searcher
        let searcher = ProteinSearcher::new(target_index)?;

        // Create query FASTA
        let query_fasta = temp_path.join("query.fasta");
        std::fs::write(&query_fasta, ">query\nATCGATCGATCGATCG")?;

        let query_index =
            ProteomeIndex::new_with_auto_filename(&query_fasta, 10, 1, "hp_lehninger2", false)?;

        query_index.process_fasta(&query_fasta, DEFAULT_PROGRESS_INTERVAL, DEFAULT_BATCH_SIZE)?;

        query_index.load_state()?;
        let query_signatures: Vec<_> =
            query_index.get_signatures().iter().map(|entry| entry.value().clone()).collect();

        // Calculate TF-IDF
        let tfidf = searcher.calculate_tfidf(&query_signatures[0]);
        assert!(tfidf >= 0.0, "TF-IDF should be non-negative");

        Ok(())
    }

    /// Test search result structure matches expected format
    #[test]
    fn test_search_result_structure() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let temp_path = temp_dir.path();

        // Create test data
        let query_fasta = temp_path.join("query.fasta");
        std::fs::write(&query_fasta, ">test_query\nATCGATCGATCGATCG")?;

        let target_fasta = temp_path.join("target.fasta");
        std::fs::write(&target_fasta, ">test_target\nATCGATCGATCGATCG")?;

        // Create indices
        let target_index_path = temp_path.join("target_index");
        let target_index = ProteomeIndex::new(&target_index_path, 10, 1, "hp_lehninger2", false)?;
        target_index.process_fasta(&target_fasta, DEFAULT_PROGRESS_INTERVAL, DEFAULT_BATCH_SIZE)?;

        let searcher = ProteinSearcher::new(target_index)?;

        let query_index =
            ProteomeIndex::new_with_auto_filename(&query_fasta, 10, 1, "hp_lehninger2", false)?;
        query_index.process_fasta(&query_fasta, DEFAULT_PROGRESS_INTERVAL, DEFAULT_BATCH_SIZE)?;

        query_index.load_state()?;
        let query_signatures: Vec<_> =
            query_index.get_signatures().iter().map(|entry| entry.value().clone()).collect();

        let results = searcher.search(&query_signatures, &SearchFilters::default())?;

        if !results.is_empty() {
            let result = &results[0];

            // Test that all required fields are present and have reasonable values
            assert!(!result.query_name.is_empty());
            assert!(!result.query_md5.is_empty());
            assert!(!result.target_name.is_empty());
            assert!(!result.target_md5.is_empty());
            assert!(!result.moltype.is_empty());

            assert!(result.containment >= 0.0 && result.containment <= 1.0);
            assert!(result.jaccard >= 0.0 && result.jaccard <= 1.0);
            assert!(result.max_containment >= 0.0 && result.max_containment <= 1.0);
            assert!(result.n_intersecting_hashes > 0);
            assert!(result.ksize > 0);
            assert!(result.scaled > 0);

            // Test abundance statistics
            assert!(result.average_abund >= 0.0);
            assert!(result.median_abund >= 0.0);
            assert!(result.std_abund >= 0.0);

            assert!(
                result.containment_target_in_query >= 0.0
                    && result.containment_target_in_query <= 1.0
            );
            assert!(result.f_weighted_target_in_query >= 0.0);
        }

        Ok(())
    }

    /// Test that search results are sorted by containment score
    #[test]
    fn test_search_results_sorted() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let temp_path = temp_dir.path();

        // Create target with multiple sequences of different similarity
        let target_fasta = temp_path.join("target.fasta");
        std::fs::write(&target_fasta, ">exact_match\nATCGATCGATCGATCG\n>partial_match\nATCGATCGATCGATCA\n>no_match\nGGGGGGGGGGGGGGGG")?;

        let target_index_path = temp_path.join("target_index");
        let target_index = ProteomeIndex::new(&target_index_path, 10, 1, "hp_lehninger2", false)?;
        target_index.process_fasta(&target_fasta, DEFAULT_PROGRESS_INTERVAL, DEFAULT_BATCH_SIZE)?;

        let searcher = ProteinSearcher::new(target_index)?;

        // Create query
        let query_fasta = temp_path.join("query.fasta");
        std::fs::write(&query_fasta, ">query\nATCGATCGATCGATCG")?;

        let query_index =
            ProteomeIndex::new_with_auto_filename(&query_fasta, 10, 1, "hp_lehninger2", false)?;
        query_index.process_fasta(&query_fasta, DEFAULT_PROGRESS_INTERVAL, DEFAULT_BATCH_SIZE)?;

        query_index.load_state()?;
        let query_signatures: Vec<_> =
            query_index.get_signatures().iter().map(|entry| entry.value().clone()).collect();

        let results = searcher.search(&query_signatures, &SearchFilters::default())?;

        // Results should be sorted by containment (descending)
        for i in 1..results.len() {
            assert!(
                results[i - 1].containment >= results[i].containment,
                "Results should be sorted by containment score"
            );
        }

        Ok(())
    }

    /// Test search stats calculation
    #[test]
    fn test_search_stats_calculation() {
        // This would need a proper test with actual signatures
        // For now, just test the structure
        let stats = SearchStats {
            total_signatures: 100,
            kmer_protein_index: Arc::new(KmerProteinIndex::empty()),
        };

        assert_eq!(stats.total_signatures, 100);
    }

    /// Test basic TF-IDF calculation structure
    #[test]
    fn test_tfidf_calculation_structure() -> Result<()> {
        // Create a temporary directory for the test
        let temp_dir = TempDir::new()?;
        let temp_path = temp_dir.path().join("test.db");

        // Create a proper index with a database path
        let index = ProteomeIndex::new(&temp_path, 10, 5, "hp_lehninger2", false)?;

        let query = ProteinSketch::new("test", 10, 5, "hp_lehninger2")?;
        let stats = SearchStats {
            total_signatures: 100,
            kmer_protein_index: Arc::new(KmerProteinIndex::empty()),
        };

        let searcher = ProteinSearcher {
            index,
            stats,
            target_list: Vec::new(),
            sig_cache: DashMap::new(),
            query_kmer_frequencies: None,
            total_queries: 0,
            db_n_kmers: 0,
            db_n_residues: 0.0,
            length_counts: None,
            ell_table: None,
            asked_area: KaArea::Residues,
            target_n_hashes: OnceLock::new(),
            extension: None,
            pr_same_scope: PrSameScope::default(),
            database_classes: None,
            index_rule: Some(PrSameScope::default()),
            seg_mask: false,
        };

        let tfidf = searcher.calculate_tfidf(&query);
        assert!(tfidf >= 0.0);

        Ok(())
    }

    // From Sourmash values:
    // $ sourmash sig overlap -k 12 ced9.fasta.hp.k12-15.scaled1.sig.zip bcl2.fasta.hp.k12-15.scaled1.sig.zip

    // == This is sourmash version 4.9.4. ==
    // == Please cite Irber et. al (2024), doi:10.21105/joss.06830. ==

    // loaded one signature each from ced9.fasta.hp.k12-15.scaled1.sig.zip and bcl2.fasta.hp.k12-15.scaled1.sig.zip
    // size_estimate_inaccurate: False
    // first signature:
    //   signature filename: ced9.fasta.hp.k12-15.scaled1.sig.zip
    //   signature name: sp|P41958|CED9_CAEEL Apoptosis regulator ced-9 OS=Caenorhabditis elegans OX=6239 GN=ced-9 PE=1 SV=1
    //   source filename: ced9.fasta
    //   md5: 5baa6059c3306c2b6a500abd929d539d
    //   k=12 molecule=hp num=0 scaled=1 track_abundance=False
    //   size: 264
    //   sum hashes: 264
    //   signature license: CC0

    // second signature:
    //   signature filename: bcl2.fasta.hp.k12-15.scaled1.sig.zip
    //   signature name: sp|P10415|BCL2_HUMAN Apoptosis regulator Bcl-2 OS=Homo sapiens OX=9606 GN=BCL2 PE=1 SV=2
    //   source filename: bcl2.fasta
    //   md5: b6da406482d741a9d49f406684c17e17
    //   k=12 molecule=hp num=0 scaled=1 track_abundance=False
    //   size: 220
    //   sum hashes: 220
    //   signature license: CC0

    // --- Similarity measures ---
    // jaccard similarity:          0.05217
    // first contained in second:   0.09091 (cANI: 0.81887)
    // second contained in first:   0.10909 (cANI: 0.83141)
    // average containment ANI:     0.82514

    // --- Hash overlap summary ---
    // number of hashes in first:   264
    // number of hashes in second:  220

    // number of hashes in common:  24
    // only in first:               240
    // only in second:              196
    // total (union):               460
    const BCL2_CED9_K12: ExpectedSimilarity = ExpectedSimilarity {
        ksize: 12,
        n_intersecting_hashes: 24,
        containment: 0.09091,
        jaccard: 0.05217,
        max_containment: 0.10909,
        containment_target_in_query: 0.10909,
        average_abund: 1.0625,
        median_abund: 1.0,
        std_abund: 0.099_913_156_735_681_66,
        matched_regions_count: 13,
    };

    // From Sourmash values:
    // $ sourmash sig overlap -k 15 ced9.fasta.hp.k12-15.scaled1.sig.zip bcl2.fasta.hp.k12-15.scaled1.sig.zip
    // == This is sourmash version 4.9.4. ==
    // == Please cite Irber et. al (2024), doi:10.21105/joss.06830. ==

    // loaded one signature each from ced9.fasta.hp.k12-15.scaled1.sig.zip and bcl2.fasta.hp.k12-15.scaled1.sig.zip
    // size_estimate_inaccurate: False
    // first signature:
    // signature filename: ced9.fasta.hp.k12-15.scaled1.sig.zip
    // signature name: sp|P41958|CED9_CAEEL Apoptosis regulator ced-9 OS=Caenorhabditis elegans OX=6239 GN=ced-9 PE=1 SV=1
    // source filename: ced9.fasta
    // md5: 61094124a51b6d4802c37cd7bb43fad5
    // k=15 molecule=hp num=0 scaled=1 track_abundance=False
    // size: 266
    // sum hashes: 266
    // signature license: CC0

    // second signature:
    // signature filename: bcl2.fasta.hp.k12-15.scaled1.sig.zip
    // signature name: sp|P10415|BCL2_HUMAN Apoptosis regulator Bcl-2 OS=Homo sapiens OX=9606 GN=BCL2 PE=1 SV=2
    // source filename: bcl2.fasta
    // md5: 26546d1eea2143522424bc59a5ded0f5
    // k=15 molecule=hp num=0 scaled=1 track_abundance=False
    // size: 225
    // sum hashes: 225
    // signature license: CC0

    // --- Similarity measures ---
    // jaccard similarity:          0.01029
    // first contained in second:   0.01880 (cANI: 0.76725)
    // second contained in first:   0.02222 (cANI: 0.77586)
    // average containment ANI:     0.77156

    // --- Hash overlap summary ---
    // number of hashes in first:   266
    // number of hashes in second:  225

    // number of hashes in common:  5
    // only in first:               261
    // only in second:              220
    // total (union):               486
    const BCL2_CED9_K15: ExpectedSimilarity = ExpectedSimilarity {
        ksize: 15,
        n_intersecting_hashes: 5,
        containment: 0.018796992481203006,
        jaccard: 0.0102880658436214,
        max_containment: 0.022222222222222223,
        containment_target_in_query: 0.022222222222222223,
        average_abund: 1.0,
        median_abund: 1.0,
        std_abund: 0.0,
        matched_regions_count: 1,
    };

    #[rstest]
    #[case::k12(ced9_sketch_k12(), bcl2_sketch_k12(), BCL2_CED9_K12)]
    #[case::k15(ced9_sketch_k15(), bcl2_sketch_k15(), BCL2_CED9_K15)]
    fn test_calculate_similarity_bcl2_ced9(
        #[case] query_sketch: ProteinSketch,
        #[case] target_sketch: ProteinSketch,
        #[case] expected: ExpectedSimilarity,
    ) -> Result<()> {
        // Use the standalone calculate_similarity function for simple 1v1 comparisons
        // WHY: This is much simpler than creating a searcher and index just to test similarity.
        // The standalone function is designed exactly for this use case - 1v1 comparisons without
        // database context. TF-IDF and overlap probability will be defaults (0.0 and 1.0), which
        // is correct for 1v1 comparisons where these metrics are meaningless.
        let result = calculate_similarity(&query_sketch, &target_sketch)
            .expect("Should find similarity between CED9 and BCL2");

        // Assertions are now readable
        assert_eq!(result.n_intersecting_hashes, expected.n_intersecting_hashes);
        assert_relative_eq!(result.containment, expected.containment, epsilon = 1e-5);
        assert_relative_eq!(result.jaccard, expected.jaccard, epsilon = 1e-5);
        assert_relative_eq!(result.max_containment, expected.max_containment, epsilon = 1e-5);
        assert_relative_eq!(result.average_abund, expected.average_abund, epsilon = 1e-5);
        assert_eq!(result.matched_regions.len(), expected.matched_regions_count);

        // Verify database-specific metrics are defaults for 1v1 comparisons
        assert_eq!(result.query_tfidf, 0.0, "query_tfidf should be 0.0 for 1v1 comparisons");
        assert_eq!(
            result.mean_matched_kmer_freq, 0.0,
            "mean_matched_kmer_freq should be 0.0 for 1v1 comparisons"
        );
        assert_eq!(
            result.sum_matched_kmer_freq, 0.0,
            "sum_matched_kmer_freq should be 0.0 for 1v1 comparisons"
        );
        assert_eq!(
            result.query_expected_shared_kmers, 0.0,
            "query_expected_shared_kmers should be 0.0 for 1v1 comparisons"
        );
        assert_eq!(
            result.query_enrichment, 0.0,
            "query_enrichment should be 0.0 for 1v1 comparisons"
        );
        assert_eq!(
            result.joint_kmer_freq, 0.0,
            "joint_kmer_freq should be 0.0 without query frequencies"
        );

        Ok(())
    }

    /// Test the public search() method with a real database (multiple signatures)
    ///
    /// This test uses:
    /// - Target database: bcl2_first25 (multiple BCL2 family proteins) + bcl2.fasta (single BCL2)
    /// - Query: ced9.fasta (single CED9 sequence)
    ///
    /// This properly tests TF-IDF and overlap probability metrics since we have multiple
    /// signatures in the database where some k-mers are common and others are rare.
    #[test]
    fn test_search_database_bcl2_ced9() -> Result<()> {
        let ksize = 12;
        let scaled = 1;
        let moltype = "hp_lehninger2";

        // Create temporary directory for the index
        let temp_dir = TempDir::new()?;
        let temp_path = temp_dir.path();

        // Create target index with both bcl2_first25 and bcl2.fasta
        let target_index_path = temp_path.join("target_index");
        let target_index = ProteomeIndex::new(&target_index_path, ksize, scaled, moltype, true)?;

        // Process the bcl2_first25 FASTA (contains multiple BCL2 family proteins)
        // WHY: This gives us a database with multiple signatures, enabling meaningful
        // TF-IDF and overlap probability calculations. Some k-mers will appear in many
        // signatures (common) while others will appear in few (rare).
        // This fasta already includes the BCL2 sequence, so we don't need to add it again.
        target_index.process_fasta(TEST_FASTA_GZ, 0, DEFAULT_BATCH_SIZE)?;

        // Verify we have multiple signatures in the index
        let signature_count = target_index.signature_count();
        assert!(
            signature_count == 25,
            "Should have 26 signatures in the database, got {}",
            signature_count
        );

        // Create searcher from the index
        let searcher = ProteinSearcher::new(target_index)?;

        // Create query index from CED9 in a temporary directory
        // WHY: new_with_auto_filename creates the database next to the input file, which causes
        // RocksDB lock conflicts when tests run in parallel. Using a temporary directory ensures
        // each test run has its own isolated database path.
        let query_index_path = temp_path.join("query_index");
        let query_index = ProteomeIndex::new(&query_index_path, ksize, scaled, moltype, true)?;

        query_index.process_fasta(TEST_CED9_FASTA, 0, DEFAULT_BATCH_SIZE)?;

        // Get query signatures
        query_index.load_state()?;
        let query_signatures: Vec<_> =
            query_index.get_signatures().iter().map(|entry| entry.value().clone()).collect();

        assert_eq!(query_signatures.len(), 1, "Should have exactly one query signature (CED9)");

        // Perform search using the public search() method
        let results = searcher.search(&query_signatures, &SearchFilters::default())?;

        // Should find at least one match (CED9 should match BCL2 and potentially other BCL2 family members)
        assert_eq!(
            results.len(),
            25,
            "Should find exactly 25 matches between CED9 and BCL2 database"
        );

        // Find the result for the canonical BCL2 sequence
        let bcl2_result = results
            .iter()
            .find(|r| r.target_name.contains("BCL2_HUMAN"))
            .expect("Should find a match with BCL2_HUMAN");

        // Verify basic metadata
        assert!(
            bcl2_result.query_name.contains("CED9_CAEEL"),
            "Query name should contain CED9_CAEEL"
        );
        assert!(
            bcl2_result.target_name.contains("BCL2_HUMAN"),
            "Target name should contain BCL2_HUMAN"
        );
        assert_eq!(bcl2_result.ksize, ksize);
        assert_eq!(bcl2_result.scaled, scaled);
        // Results carry the normalized moltype, not the spelling the index was created with.
        assert_eq!(bcl2_result.moltype, "hp_lehninger2");

        // Verify we have intersecting k-mers
        assert!(
            bcl2_result.n_intersecting_hashes > 0,
            "Should have intersecting k-mers between CED9 and BCL2"
        );

        // Verify similarity metrics are within valid ranges
        assert!(
            bcl2_result.containment > 0.0 && bcl2_result.containment <= 1.0,
            "Containment should be in [0, 1], got {}",
            bcl2_result.containment
        );
        assert!(
            bcl2_result.jaccard > 0.0 && bcl2_result.jaccard <= 1.0,
            "Jaccard should be in [0, 1], got {}",
            bcl2_result.jaccard
        );

        // Verify TF-IDF is meaningful (should not be 0 with multiple signatures)
        // WHY: With multiple signatures in the database, some k-mers will be rare and have
        // higher IDF values, making TF-IDF > 0. In a real database search, TF-IDF helps
        // identify matches based on rare, significant k-mers.
        // Compared approximately, not with ==: this is a sum over a HashMap keyed by k-mer
        // hash, so the summation order (and therefore the last bits) depends on the hash
        // values themselves.
        approx::assert_relative_eq!(bcl2_result.query_tfidf, 565.119680433367, epsilon = 1e-9);
        // Coverage score: the 24 shared k-mers' IDF sums to 36.51 (mean 1.52, so a typical
        // shared k-mer sits in about 5 of the 25 targets), times 239^-0.5 for BCL2_HUMAN's
        // 239 residues. Exact, since the IDF values are summed in sorted-hash order.
        assert_eq!(bcl2_result.coverage_score, 2.3615440227079945);

        assert!(
            bcl2_result.mean_matched_kmer_freq > 0.0,
            "mean_matched_kmer_freq should be > 0.0, got {}",
            bcl2_result.mean_matched_kmer_freq
        );

        // joint_kmer_freq is 0.0 because set_query_frequencies() was not called
        assert_eq!(
            bcl2_result.joint_kmer_freq, 0.0,
            "joint_kmer_freq should be 0.0 without query frequencies, got {}",
            bcl2_result.joint_kmer_freq
        );

        // Verify matched regions are present
        assert!(
            !bcl2_result.matched_regions.is_empty(),
            "Should find matched regions between CED9 and BCL2"
        );

        // Verify results are sorted by containment (descending)
        // WHY: The search() method sorts results by containment score, with the best matches first.
        // This is a key feature of the search API - users expect results in order of relevance.
        for i in 1..results.len() {
            assert!(
                results[i - 1].containment >= results[i].containment,
                "Results should be sorted by containment (descending), but result {} has containment {} and result {} has containment {}",
                i - 1,
                results[i - 1].containment,
                i,
                results[i].containment
            );
        }

        Ok(())
    }

    /// Test joint_kmer_freq is computed correctly when set_query_frequencies() is called.
    ///
    /// Key invariant: when total_queries=1 and every query k-mer has frequency 1
    /// (i.e. the "query proteome" is a single sequence),
    ///   joint_kmer_freq = Σ (freq_q[h]/1) * (freq_t[h]/N_targets)
    ///               = Σ freq_t[h]/N_targets
    ///               = sum_matched_kmer_freq
    /// so the two metrics must be equal in this degenerate case.
    #[test]
    fn test_joint_kmer_freq_two_pass() -> Result<()> {
        let ksize = 12;
        let scaled = 1;
        let moltype = "hp_lehninger2";

        let temp_dir = TempDir::new()?;
        let target_index_path = temp_dir.path().join("target_index");
        let target_index = ProteomeIndex::new(&target_index_path, ksize, scaled, moltype, true)?;
        target_index.process_fasta(TEST_FASTA_GZ, 0, DEFAULT_BATCH_SIZE)?;

        let mut searcher = ProteinSearcher::new(target_index)?;

        // Build a query sketch for CED9
        let mut query_sig = ProteinSketch::new("ced9_query", ksize, scaled, moltype)?;
        let ced9_seq = {
            let mut reader = needletail::parse_fastx_file(TEST_CED9_FASTA)
                .map_err(|e| anyhow::anyhow!("{}", e))?;
            let record = reader.next().unwrap().map_err(|e| anyhow::anyhow!("{}", e))?;
            std::str::from_utf8(&record.seq()).unwrap().to_uppercase()
        };
        query_sig.add_protein(&ced9_seq, true)?;

        // Simulate a "query proteome" of 1 sequence: every k-mer in ced9 has freq=1
        let qfreqs: HashMap<u64, usize> =
            query_sig.signature().minhash.mins().iter().map(|&h| (h, 1usize)).collect();
        let total_queries = 1;
        searcher.set_query_frequencies(qfreqs, total_queries);

        let results = searcher.search_one(&query_sig, &SearchFilters::default(), total_queries);

        // Find bcl2 result
        let bcl2_result = results
            .iter()
            .find(|r| r.target_name.contains("BCL2_HUMAN"))
            .expect("Should find BCL2_HUMAN in results");

        // With total_queries=1 and all query k-mer frequencies=1:
        //   joint_kmer_freq = sum_matched_kmer_freq (exact equality)
        // joint_kmer_freq must equal sum_matched_kmer_freq when total_queries=1, all query freqs=1
        assert_relative_eq!(
            bcl2_result.joint_kmer_freq,
            bcl2_result.sum_matched_kmer_freq,
            epsilon = 1e-12
        );

        // Also verify it's non-zero (there's an actual intersection)
        assert!(
            bcl2_result.joint_kmer_freq > 0.0,
            "joint_kmer_freq should be > 0.0, got {}",
            bcl2_result.joint_kmer_freq
        );

        Ok(())
    }

    fn sketch_pair(ksize: u32, scaled: u32) -> (ProteinSketch, ProteinSketch) {
        let (qn, qs) = read_first_fasta_record(TEST_CED9_FASTA).unwrap();
        let (tn, ts) = read_first_fasta_record(TEST_BLC2_FASTA).unwrap();
        (
            ProteinSketch::from_protein_sequence(&qn, &qs, ksize, scaled, "hp_lehninger2").unwrap(),
            ProteinSketch::from_protein_sequence(&tn, &ts, ksize, scaled, "hp_lehninger2").unwrap(),
        )
    }

    fn span(r: &MatchedRegion) -> (u32, u32, u32, u32) {
        (r.start, r.end, r.target_start, r.target_end)
    }

    /// Recounts `n_shared` without the region code: shared k-mer starts on the region's own
    /// diagonal whose whole window lies inside the span.
    fn recount_shared_on_diagonal(
        query: &ProteinSketch,
        target: &ProteinSketch,
        region: &MatchedRegion,
    ) -> u32 {
        let ksize = query.protein_ksize();
        let diagonal = region.target_start as i64 - region.start as i64;
        let mut n = 0;
        for hash in query.intersect(target) {
            for &qpos in &query.kmer_positions()[&hash] {
                let qpos = qpos as u32;
                let inside = region.start <= qpos && qpos + ksize <= region.end;
                let on_diagonal = target.kmer_positions()[&hash]
                    .iter()
                    .any(|&tpos| tpos as i64 - qpos as i64 == diagonal);
                if inside && on_diagonal {
                    n += 1;
                }
            }
        }
        n
    }

    /// A sampled sketch keeps a k-mer by hash value, so at scaled=s roughly 1/s of the shared
    /// k-mers survive and they are rarely adjacent. The sampled path grows each survivor
    /// back out to the full exact match it sits in, so every region it reports must be one of
    /// the dense path's regions, span for span, and never a fragment of one. What it cannot
    /// do is report a match none of whose k-mers survived, so the count only falls.
    ///
    /// CED9 vs BCL2 at hp k=12 has 13 dense regions. The survivors at each scaled are fixed
    /// by the hash cutoff, so they are asserted exactly.
    #[rstest]
    #[case::scaled_2(2, 7)]
    #[case::scaled_5(5, 4)]
    #[case::scaled_10(10, 1)]
    fn test_sampled_regions_are_whole_dense_regions(
        #[case] scaled: u32,
        #[case] expected_regions: usize,
    ) {
        let (dq, dt) = sketch_pair(12, 1);
        let dense = find_matched_regions(&dq, &dt, &dq.intersect(&dt));
        assert_eq!(dense.len(), 13);

        let (sq, st) = sketch_pair(12, scaled);
        let sampled = find_matched_regions(&sq, &st, &sq.intersect(&st));
        assert_eq!(sampled.len(), expected_regions);

        let dense_spans: Vec<_> = dense.iter().map(span).collect();
        for r in &sampled {
            let i = dense_spans
                .iter()
                .position(|&d| d == span(r))
                .unwrap_or_else(|| panic!("sampled region {:?} is not a dense region", span(r)));
            assert_eq!(r.subseq, dense[i].subseq);
            assert_eq!(r.target_subseq, dense[i].target_subseq);
            assert_eq!(r.moltype_seq, dense[i].moltype_seq);
            assert_eq!(r.length, dense[i].length);
            assert_eq!(r.n_shared, recount_shared_on_diagonal(&sq, &st, r), "{:?}", span(r));
            assert!(r.n_shared <= dense[i].n_shared);
        }
    }

    /// The four survivors at scaled=5, with the sampled k-mer count each one rests on.
    /// GVVVCGRMMFSLK kept 2 of its 2 k-mers; the other three kept 1 each, and the 19-residue
    /// QCPMSYGRLIGLISFGGFV match was recovered in full from that single k-mer.
    #[test]
    fn test_sampled_regions_scaled_5_exact() {
        let (q, t) = sketch_pair(12, 5);
        let regions = find_matched_regions(&q, &t, &q.intersect(&t));
        let got: Vec<_> = regions
            .iter()
            .map(|r| (r.start, r.end, r.target_start, r.target_end, r.n_shared, r.subseq.as_str()))
            .collect();
        assert_eq!(
            got,
            [
                (145, 159, 130, 144, 1, "FSLYQDVVRTVGNA"),
                (162, 181, 138, 157, 1, "QCPMSYGRLIGLISFGGFV"),
                (253, 266, 80, 93, 1, "MIGAGVTAGAIGI"),
                (267, 280, 200, 213, 2, "GVVVCGRMMFSLK"),
            ]
        );
    }

    /// At k=15 the only dense region is the 19-residue landmark, held up by 5 shared k-mers.
    /// The sampled path reports it at every scaled here, with the span intact and `n_shared`
    /// falling to however many of the 5 the cutoff kept: all 5 at scaled=2 (the hash values
    /// happen to land low), 3 at scaled=5, 1 at scaled=10.
    #[rstest]
    #[case::scaled_1(1, 5)]
    #[case::scaled_2(2, 5)]
    #[case::scaled_5(5, 3)]
    #[case::scaled_10(10, 1)]
    fn test_sampled_landmark_k15(#[case] scaled: u32, #[case] n_shared: u32) {
        let (q, t) = sketch_pair(15, scaled);
        let regions = find_matched_regions(&q, &t, &q.intersect(&t));
        assert_eq!(regions.len(), 1);
        let r = &regions[0];
        assert_eq!(span(r), (162, 181, 138, 157));
        assert_eq!(r.subseq, "QCPMSYGRLIGLISFGGFV");
        assert_eq!(r.length, 19);
        assert_eq!(r.n_shared, n_shared);
        assert_eq!(r.n_shared, recount_shared_on_diagonal(&q, &t, r));
    }

    /// The seed window's own residues must agree; a run is never grown from a k-mer pair that
    /// only shares a hash. Two identical 20-mers on a diagonal with a substitution between
    /// them are two runs, not one bridged run: exact_run_around stops at the mismatch.
    #[test]
    fn test_exact_run_stops_at_mismatch() {
        // BCL2 positions 138..157 and the same stretch with one residue changed in the middle.
        let q = b"RDGVNWGRIVAFFEFGGVM";
        let t = b"RDGVNWGRIVKFFEFGGVM"; // A -> K at index 10
        let agree = residues_agree("protein20");
        assert_eq!(exact_run_around(q, t, 0, 0, 5, &agree), Some((0, 10)));
        assert_eq!(exact_run_around(q, t, 12, 12, 5, &agree), Some((11, 19)));
        assert_eq!(
            exact_run_around(q, t, 8, 8, 5, &agree),
            None,
            "window 8..13 crosses the mismatch"
        );
        // A seed near the end grows left to the mismatch and right to the sequence end.
        assert_eq!(exact_run_around(q, t, 14, 14, 5, &agree), Some((11, 19)));
    }

    /// An ambiguous residue agrees with either residue it stands for, so a run grows through
    /// it. Under protein20 the raw sequences are compared: BCL2 residues 1-19 with Asp10
    /// written as B run against the real fragment end to end, and a query Z against a target
    /// Asp is a mismatch, since Z stands for Glu or Gln. Under an HP alphabet the stored
    /// sequence already holds the class, so the same run is exact.
    #[test]
    fn test_exact_run_grows_through_an_ambiguous_residue() {
        let q = b"MAHAGRTGYBNREIVMKYI";
        let t = b"MAHAGRTGYDNREIVMKYI";
        let agree = residues_agree("protein20");
        assert_eq!(exact_run_around(q, t, 0, 0, 5, &agree), Some((0, 19)));
        assert_eq!(exact_run_around(q, t, 7, 7, 5, &agree), Some((0, 19)));

        let z = b"MAHAGRTGYZNREIVMKYI";
        assert_eq!(exact_run_around(z, t, 0, 0, 5, &agree), Some((0, 9)));
        assert_eq!(exact_run_around(z, t, 7, 7, 5, &agree), None);

        let hp = residues_agree("hp_lehninger2");
        let q_hp = b"hhphhpphpppphhhhpph";
        assert_eq!(exact_run_around(q_hp, q_hp, 0, 0, 5, &hp), Some((0, 19)));
        // sdm12 keeps Asp and Asn apart, so the stored query keeps its B, and B agrees with
        // the class of D and of N but not with the class of A.
        let sdm12 = residues_agree("sdm12");
        let encode = residue_encoder("sdm12");
        assert!(sdm12(b'B', encode(b'D')));
        assert!(sdm12(b'B', encode(b'N')));
        assert!(!sdm12(b'B', encode(b'A')));
    }

    /// `protein20` sketches store no encoded copy of the sequence (the full alphabet encodes to
    /// itself), so the walk has to fall back to the raw sequence. BCL2 and BCL-xL share the
    /// 16-residue BH1 stretch ELFRDGVNWGRIVAFF, 7 k-mers at k=10. Every sampled sketch that
    /// keeps any of the 7 reports the whole stretch, with `moltype_seq` empty as on the dense
    /// path; at scaled=10 none of the 7 survive and the match is missed outright.
    #[rstest]
    #[case::scaled_1(1, 7)]
    #[case::scaled_2(2, 4)]
    #[case::scaled_5(5, 3)]
    #[case::scaled_10(10, 0)]
    fn test_sampled_regions_protein20_fall_back_to_raw_sequence(
        #[case] scaled: u32,
        #[case] n_shared: u32,
    ) {
        let (qn, qs) = read_fasta_record(TEST_BLC2_FASTA, "BCL2_HUMAN").unwrap();
        let (tn, ts) = read_fasta_record(TEST_FASTA_GZ, "B2CL1_HUMAN").unwrap();
        let q = ProteinSketch::from_protein_sequence(&qn, &qs, 10, scaled, "protein20").unwrap();
        let t = ProteinSketch::from_protein_sequence(&tn, &ts, 10, scaled, "protein20").unwrap();
        assert!(q.get_moltype_sequence().is_none());
        let intersection = q.intersect(&t);
        assert_eq!(intersection.len() as u32, n_shared);

        let regions = find_matched_regions(&q, &t, &intersection);
        if n_shared == 0 {
            assert!(regions.is_empty());
            return;
        }
        assert_eq!(regions.len(), 1);
        let r = &regions[0];
        assert_eq!(span(r), (135, 151, 128, 144));
        assert_eq!(r.subseq, "ELFRDGVNWGRIVAFF");
        assert_eq!(r.target_subseq, "ELFRDGVNWGRIVAFF");
        assert_eq!(r.moltype_seq, "");
        assert_eq!(r.length, 16);
        assert_eq!(r.n_shared, n_shared);
        assert_eq!(r.n_shared, recount_shared_on_diagonal(&q, &t, r));
    }

    /// The sampled path needs the stored sequences to grow a seed; without them it reports
    /// nothing rather than a scatter of single k-mers.
    #[test]
    fn test_sampled_regions_need_stored_sequences() {
        let (q, t) = sketch_pair(12, 5);
        let mut bare = ProteinSketch::new("bare", 12, 5, "hp_lehninger2").unwrap();
        for (h, positions) in q.kmer_positions() {
            bare.kmer_positions_mut().insert(*h, positions.clone());
        }
        assert!(bare.get_moltype_sequence().is_none());
        assert_eq!(find_matched_regions(&bare, &t, &q.intersect(&t)).len(), 0);
    }

    /// Checks `MatchedRegion::n_shared` (surfaced as the CSV's `region_n_shared_kmers`)
    /// against an independent count of real k-mer positions, for every named HP alphabet.
    ///
    /// At scaled=1 FracMinHash keeps every k-mer, so the dense region path sets `n_shared` to
    /// its consecutive-k-mer count, which must equal `length - ksize + 1`. Rather than
    /// trusting that reasoning, this test recomputes the count a different way: for each
    /// region, it walks `kmer_positions` (the sketch's own record of where each retained k-mer
    /// starts) and counts how many positions fall inside the region's span, then asserts
    /// that matches both the field and the formula. Repeated for every named HP
    /// alphabet (including hp_thomas_dill_no_c) since each partitions residues into H/P
    /// differently, and the position bookkeeping has to hold for all of them, not just one.
    #[test]
    fn test_region_shared_kmer_count_exact_at_scaled_one_all_alphabets() {
        use crate::alphabets::Alphabet;

        // Real sequence (already used elsewhere in this codebase for HP-alphabet regression
        // tests, see test_hp_encoding.rs) - self-hit so every alphabet reliably finds a region.
        let seq = "MKTAYIAKQRFLVSNSQLAGKRILVTQADTFMGPTLCEVFAEMG";
        let ksize = 8;

        for alpha in Alphabet::hp_family() {
            let moltype = alpha.to_moltype();
            let sketch = ProteinSketch::from_protein_sequence("self", seq, ksize, 1, moltype)
                .unwrap_or_else(|e| panic!("{moltype}: from_protein_sequence failed: {e}"));

            let shared = sketch.mins_as_set();
            let regions = find_matched_regions(&sketch, &sketch, &shared);
            assert!(!regions.is_empty(), "{moltype}: self-hit should find at least one region");

            let kmer_positions = sketch.kmer_positions();
            for region in &regions {
                let window_end = (region.end as usize).saturating_sub(ksize as usize) + 1;
                let n_in_region = kmer_positions
                    .values()
                    .flatten()
                    .filter(|&&p| p >= region.start as usize && p < window_end)
                    .count();
                assert_eq!(
                    n_in_region as u32, region.n_shared,
                    "{moltype}: region {:?} n_shared mismatch",
                    region.subseq
                );
                assert_eq!(region.n_shared, region.length - ksize + 1);
            }
        }
    }

    /// CED-9 against the 25 BCL-2-like proteins, exact search at hp_lehninger2 k=15. BCL2
    /// shares one 19-residue region with CED-9. An exact region is one unbroken run, so its
    /// run length is its length. pr_same is recounted here from the two HP strings, and the
    /// run E-value from the formula with m = 280 CED-9 residues, n the 9,288 residues of the
    /// 25 targets (summed here from their stored sequences), and 25 targets.
    #[test]
    fn region_run_evalue_on_exact_regions_uses_the_whole_region() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let index = ProteomeIndex::new(temp_dir.path().join("t"), 15, 1, "hp_lehninger2", true)?;
        index.process_fasta(TEST_FASTA_GZ, 0, DEFAULT_BATCH_SIZE)?;
        let mut searcher = ProteinSearcher::new(index)?;
        searcher.set_pr_same_scope(PrSameScope::Pair)?;
        let query_index =
            ProteomeIndex::new(temp_dir.path().join("q"), 15, 1, "hp_lehninger2", true)?;
        query_index.process_fasta(TEST_CED9_FASTA, 0, DEFAULT_BATCH_SIZE)?;
        query_index.load_state()?;
        let query = query_index.get_signatures().iter().next().unwrap().value().clone();
        let results = searcher.search(std::slice::from_ref(&query), &SearchFilters::default())?;
        let bcl2 = results.iter().find(|r| r.target_name.contains("BCL2_HUMAN")).unwrap();
        let target = searcher.index.get_signature_by_md5(&bcl2.target_md5)?.unwrap();
        let h_fraction =
            |enc: &str| enc.bytes().filter(|&b| b == b'h').count() as f64 / enc.len() as f64;
        let (hq, ht) = (
            h_fraction(query.get_moltype_sequence().unwrap()),
            h_fraction(target.get_moltype_sequence().unwrap()),
        );
        let pr_same = hq * ht + (1.0 - hq) * (1.0 - ht);
        // n, counted here from the FASTA rather than from the index.
        let mut reader = needletail::parse_fastx_file(TEST_FASTA_GZ)?;
        let mut n = 0;
        while let Some(record) = reader.next() {
            n += record?.num_bases();
        }
        assert_eq!((n, searcher.index.total_residues()), (9288, 9288));
        let n = n as f64;
        assert_eq!(bcl2.matched_regions.len(), 1);
        let region = &bcl2.matched_regions[0];
        assert_eq!((region.length, region.run_length), (19, 19));
        assert_relative_eq!(region.pr_same.unwrap(), pr_same, epsilon = 1e-12);
        assert_relative_eq!(pr_same, 0.502_375_971_309_025_7, epsilon = 1e-12);
        let expected = ((1.0 - pr_same) * 280.0 * n + 25.0 * 279.0 + n) * pr_same.powi(19);
        assert_relative_eq!(region.run_evalue.unwrap(), expected, max_relative = 1e-12);
        assert_relative_eq!(region.run_evalue.unwrap(), 2.734_975_961_520_32, epsilon = 1e-9);

        // From the region: its 19 positions all agree, n_h of them h. With
        // the shares s_h = hq ht / pr_same, s_p = (1 - hq)(1 - ht) / pr_same, and 2
        // pseudo-counts for each of the 2 classes, f_h = (n_h + 4 s_h) / 23 and
        // pr_same = 1 / (sqrt f_h + sqrt f_p)^2.
        searcher.set_pr_same_scope(PrSameScope::Region)?;
        let results = searcher.search(std::slice::from_ref(&query), &SearchFilters::default())?;
        let bcl2 = results.iter().find(|r| r.target_name.contains("BCL2_HUMAN")).unwrap();
        let local = &bcl2.matched_regions[0];
        let q_enc = query.get_moltype_sequence().unwrap().as_bytes();
        let n_h =
            q_enc[local.start as usize..local.end as usize].iter().filter(|&&b| b == b'h').count();
        let s_h = hq * ht / pr_same;
        let f_h = (n_h as f64 + 4.0 * s_h) / 23.0;
        let by_hand = 1.0 / (f_h.sqrt() + (1.0 - f_h).sqrt()).powi(2);
        assert_relative_eq!(local.pr_same.unwrap(), by_hand, epsilon = 1e-12);
        let expected = ((1.0 - by_hand) * 280.0 * n + 25.0 * 279.0 + n) * by_hand.powi(19);
        assert_relative_eq!(local.run_evalue.unwrap(), expected, max_relative = 1e-12);
        println!("CED-9/BCL2 region: n_h {n_h} of 19, pr_same {by_hand:.6}, run E {expected:.6}");
        Ok(())
    }

    /// CED-9 against the 25 BCL-2-like proteins, extended at hp_lehninger2 k=15. The pair
    /// CED-9/BCL2 has pr_same 0.502. At mismatch penalty 0.67 a positive lambda needs pr_same
    /// below 0.67 / 1.67 = 0.401, so there is none: no Karlin-Altschul E-value, and
    /// region_evalue falls back to the run E-value times the step factor
    /// (`EvalueSource::RunStep`). At penalty 2 the cutoff is 2/3, lambda is positive, and
    /// region_evalue is the Karlin-Altschul one.
    #[test]
    fn region_evalue_falls_back_to_run_step_without_a_positive_lambda() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let index = ProteomeIndex::new(temp_dir.path().join("t"), 15, 1, "hp_lehninger2", true)?;
        index.process_fasta(TEST_FASTA_GZ, 0, DEFAULT_BATCH_SIZE)?;
        let mut searcher = ProteinSearcher::new(index)?;
        let query_index =
            ProteomeIndex::new(temp_dir.path().join("q"), 15, 1, "hp_lehninger2", true)?;
        query_index.process_fasta(TEST_CED9_FASTA, 0, DEFAULT_BATCH_SIZE)?;
        query_index.load_state()?;
        let query = query_index.get_signatures().iter().next().unwrap().value().clone();
        // The penalties below are chosen around the whole proteins' pr_same.
        searcher.set_pr_same_scope(PrSameScope::Pair)?;
        let mut best_bcl2_region = |mismatch_penalty: f64| -> Result<MatchedRegion> {
            searcher.set_extension(Some(ExtensionParams {
                scoring: ExtensionScoring { mismatch_penalty, xdrop: 8.0 },
                ka: Some(KaParams { k: 0.03, r_database: 1.0 }),
                chain_max_gap: 0,
                chain_max_shift: 0,
            }));
            let results =
                searcher.search(std::slice::from_ref(&query), &SearchFilters::default())?;
            let bcl2 = results.iter().find(|r| r.target_name.contains("BCL2_HUMAN")).unwrap();
            Ok(bcl2.matched_regions.iter().max_by_key(|r| r.run_length).unwrap().clone())
        };

        let flat = best_bcl2_region(0.67)?;
        assert_relative_eq!(flat.pr_same.unwrap(), 0.502_375_971_309_025_7, epsilon = 1e-12);
        // Extension at this penalty runs far past the seed, but the longest stretch without a
        // mismatch is still the 19-residue exact region, with the exact search's run E-value.
        assert_eq!((flat.length, flat.n_mismatches, flat.run_length), (99, 41, 19));
        assert_relative_eq!(flat.run_evalue.unwrap(), 2.734_975_961_520_32, epsilon = 1e-9);
        assert_eq!(flat.ka_evalue, None);
        // region_evalue is the run E-value times the step factor at this pr_same.
        let factor = crate::evalue::run_step_factor(flat.pr_same.unwrap());
        assert_eq!(flat.evalue, Some(flat.run_evalue.unwrap() * factor));
        assert_relative_eq!(flat.evalue.unwrap(), 1.977_014_700_787_926_6, epsilon = 1e-9);
        assert_eq!(flat.evalue_source, Some(EvalueSource::RunStep));

        let steep = best_bcl2_region(2.0)?;
        // K m n e^(-lambda S) with n the 9,288 database residues: the same region, K and n as
        // test_cli_search_extend_mismatch_penalty at k=12, so the same E-value.
        assert_relative_eq!(steep.ka_evalue.unwrap(), 5.917_627_122_005_681_5, epsilon = 1e-9);
        assert_eq!((steep.length, steep.n_mismatches, steep.run_length), (26, 2, 19));
        assert_eq!(steep.evalue, steep.ka_evalue);
        assert_eq!(steep.evalue_source, Some(EvalueSource::Ka));
        Ok(())
    }

    /// A Karlin-Altschul E-value wins over the run E-value times the step factor, and is
    /// labelled `ka_chain` when the row is a chain of regions, whose E-value is computed
    /// another way. Without one, the run E-value times the step factor: at pr_same 0.5, a
    /// run of 16 and the sizes of `test_run_evalue_by_hand`, 6.958 x 0.5 / ln 2 = 5.019.
    #[test]
    fn choose_evalue_labels_each_source() {
        let unscored = MatchedRegion::unscored("q", "t", &MolType::new("hp_lehninger2").unwrap());
        let with = |ka: Option<f64>, run_step: Option<f64>, n_chained: u32| {
            let mut r = MatchedRegion { ka_evalue: ka, n_chained, ..unscored.clone() };
            r.choose_evalue(run_step);
            (r.evalue, r.evalue_source)
        };
        let step = run_evalue_step(run_evalue(0.5, 16, 300.0, 3000.0, 10.0), 0.5);
        let (e, source) = with(None, Some(step), 1);
        assert_relative_eq!(
            e.unwrap(),
            6.957_855_224_609_375 * 0.721_347_520_444_481_7,
            max_relative = 1e-15
        );
        assert_eq!(source, Some(EvalueSource::RunStep));
        assert_eq!(with(Some(2.0), Some(3.0), 1), (Some(2.0), Some(EvalueSource::Ka)));
        assert_eq!(with(Some(2.0), Some(3.0), 2), (Some(2.0), Some(EvalueSource::KaChain)));
        assert_eq!(with(None, None, 1), (None, None));
    }

    /// An extended region's run is its longest stretch without a mismatch: here positions
    /// 0-4 agree (hhpph), 5 does not (h against p), and 6-7 agree again, so 5.
    #[test]
    fn longest_agreeing_run_stops_at_a_mismatch() {
        let agree = residues_agree("hp_lehninger2");
        let region = MatchedRegion {
            start: 0,
            end: 8,
            target_start: 2,
            target_end: 10,
            ..MatchedRegion::unscored("q", "t", &MolType::new("hp_lehninger2").unwrap())
        };
        assert_eq!(longest_agreeing_run(b"hhpphhhp", b"pphhpphphp", &region, &agree), Some(5));
    }

    /// A span past the end of either sequence cannot be measured: None, not a run of 0,
    /// which would give a huge run E-value with no sign anything was wrong.
    #[test]
    fn longest_agreeing_run_refuses_a_span_outside_the_sequences() {
        let agree = residues_agree("hp_lehninger2");
        let unscored = MatchedRegion::unscored("q", "t", &MolType::new("hp_lehninger2").unwrap());
        let span = |start, end, target_start| MatchedRegion {
            start,
            end,
            target_start,
            target_end: target_start + (end - start),
            ..unscored.clone()
        };
        let (q, t) = (b"hhpphhhp".as_slice(), b"pphhpphphp".as_slice());
        // Query end 9 is past the 8-residue query.
        assert_eq!(longest_agreeing_run(q, t, &span(0, 9, 0), &agree), None);
        // Target 4..12 is past the 10-residue target.
        assert_eq!(longest_agreeing_run(q, t, &span(0, 8, 4), &agree), None);
        // Target 2..10 ends exactly at the target's end.
        assert_eq!(longest_agreeing_run(q, t, &span(0, 8, 2), &agree), Some(5));
    }

    /// A reduced alphabet's matches are counted on its encoded letters only. Without them
    /// there is no class sequence, rather than the amino-acid letters, which would give a
    /// pr_same near 0. `protein` stores no encoded sequence and uses the raw one.
    #[test]
    fn class_sequence_falls_back_to_raw_residues_only_for_protein() -> Result<()> {
        let with_raw_only = |moltype: &str| -> Result<ProteinSketch> {
            let mut sketch = ProteinSketch::new("x", 5, 1, moltype)?;
            sketch.set_efficient_data(ProteinSketchStore::new(
                "x".into(),
                crate::sketch::sequence_key("MKVLAAGIVG"),
                vec![],
                None,
                HashMap::new(),
                Some("MKVLAAGIVG".into()),
                None,
            ));
            Ok(sketch)
        };
        assert_eq!(class_sequence(&with_raw_only("protein")?), Some(b"MKVLAAGIVG".as_slice()));
        assert_eq!(class_sequence(&with_raw_only("hp_lehninger2")?), None);
        Ok(())
    }

    /// Residues and proteins of the QfO 2020_04 human proteome, which notebook 344 searched.
    const NB344_HUMAN_RESIDUES: f64 = 11_395_293.0;
    const NB344_HUMAN_PROTEINS: usize = 20_600;

    /// The K and r_database fit seanome/2024-kmerseek-analysis notebook 344 made under
    /// `region` (hp_lehninger2, mismatch penalty 2, give-up margin 8).
    const NB344_KA: KaParams = KaParams { k: 0.0008, r_database: 0.738 };

    /// The notebook 344 search on its two worst decoys: hp_lehninger2 k=19, scaled 1,
    /// mismatch penalty 2, give-up margin 8, and the K 0.0008 and r_database 0.738 its index
    /// fitted. The database here is TBC1D10B and FMN2 only, so m, n and the number of targets
    /// are set to the human proteome's, which puts the E-values on notebook 344's scale.
    /// Returns the region notebook 344 showed for each decoy (0-based starts: DSPP's at 1057
    /// on TBC1D10B 715, elastin's at 45 on FMN2 869), or an error naming the first that is
    /// not found.
    /// Pr(same) is counted under `region` unless `configure` sets another rule.
    fn nb344_regions(
        configure: impl Fn(&mut ProteinSearcher),
    ) -> Result<(MatchedRegion, MatchedRegion)> {
        let temp_dir = TempDir::new()?;
        let index = ProteomeIndex::new(temp_dir.path().join("t"), 19, 1, "hp_lehninger2", true)?;
        index.process_fasta(NB344_TARGETS_FASTA, 0, DEFAULT_BATCH_SIZE)?;
        let mut searcher = ProteinSearcher::new(index)?;
        searcher.set_extension(Some(ExtensionParams {
            scoring: ExtensionScoring { mismatch_penalty: 2.0, xdrop: 8.0 },
            ka: Some(NB344_KA),
            chain_max_gap: 0,
            chain_max_shift: 0,
        }));
        searcher.db_n_residues = NB344_HUMAN_RESIDUES;
        searcher.stats.total_signatures = NB344_HUMAN_PROTEINS;
        // The region rule, which these examples were measured under; `configure` may change it.
        searcher.set_pr_same_scope(PrSameScope::Region).unwrap();
        configure(&mut searcher);
        let query_index =
            ProteomeIndex::new(temp_dir.path().join("q"), 19, 1, "hp_lehninger2", true)?;
        query_index.process_fasta(NB344_DECOYS_FASTA, 0, DEFAULT_BATCH_SIZE)?;
        query_index.load_state()?;
        let queries: Vec<ProteinSketch> =
            query_index.get_signatures().iter().map(|e| e.value().clone()).collect();
        let results = searcher.search(&queries, &SearchFilters::default())?;
        let region_at = |query: &str, target: &str, start: u32, target_start: u32| {
            results
                .iter()
                .filter(|r| r.query_name.starts_with(query) && r.target_name.contains(target))
                .flat_map(|pair| &pair.matched_regions)
                .find(|r| (r.start, r.target_start) == (start, target_start))
                .cloned()
                .ok_or_else(|| {
                    anyhow::anyhow!("no {query} x {target} region at {start}, {target_start}")
                })
        };
        Ok((
            region_at("Q9NZW4__", "TB10B_HUMAN", 1057, 715)?,
            region_at("P15502__", "FMN2_HUMAN", 45, 869)?,
        ))
    }

    /// Notebook 344's worst run E-value: a dipeptide shuffle of DSPP against the KE repeat of
    /// TBC1D10B, decoy 1058-1117 on target 716-775 (1-based), 60 positions where both sides
    /// are in the same class, 58 of them polar and 2 hydrophobic (I against G at the first
    /// position, I against A at the second-last). Counted from the two whole proteins (DSPP 15%
    /// hydrophobic, TBC1D10B 53%) Pr(same class) is 0.477, which made the run E-value
    /// 4.2e-10 for what is a chance match between two polar stretches. With Pr(same) from
    /// the region it is not significant.
    #[test]
    fn region_run_evalue_holds_in_a_low_complexity_region() -> Result<()> {
        let (dspp, _) = nb344_regions(|_| {})?;
        assert_eq!(dspp.end, 1117);
        assert_eq!(dspp.run_length, 60);
        let run_evalue = dspp.run_evalue.unwrap();
        assert!(run_evalue > 1.0, "run E-value {run_evalue:.3e} on a chance region");
        assert!(dspp.ka_evalue.is_none_or(|e| e > 1.0), "KA E-value {:?}", dspp.ka_evalue);
        Ok(())
    }

    /// The two notebook 344 decoys and the CED-9/BCL2 match under the three ways of counting
    /// chance: Pr(same) from the whole proteins (`pair`), from the region,
    /// and from the whole proteins with SEG masking. `nb344_example_table` holds the checks
    /// and returns the table `write_region_pr_same_figure_data` saves.
    ///
    /// Elastin's decoy against FMN2's proline-rich stretch: 407 positions, 358 in one class,
    /// mostly hydrophobic on both sides. From the whole proteins its Karlin-Altschul E-value
    /// was 1.6e-18; from the region it gets no lambda, as pr_same is past 2/3, the most at
    /// which mismatch penalty 2 still leaves a positive one. SEG masks both stretches, so
    /// neither decoy keeps a region at all. CED-9/BCL2 is a real match in ordinary sequence
    /// (k=15, same penalty and human-sized database): from the region its Karlin-Altschul
    /// E-value is 3,737 against 2,325 from the whole proteins, and SEG leaves it alone.
    #[test]
    fn nb344_examples_under_each_pr_same_rule() -> Result<()> {
        print!("{}", nb344_example_table()?);
        Ok(())
    }

    /// What `region-scaled` costs in a low-complexity region: the DSPP decoy against
    /// TBC1D10B of `region_run_evalue_holds_in_a_low_complexity_region`, a chance match of
    /// 60 positions where both sides are in the same class, 58 of them polar and 2
    /// hydrophobic. DSPP is 15% hydrophobic and TBC1D10B 53%, so their compositions overlap
    /// by 0.832, and scaling by that takes Pr(same) from 0.715 to 0.595. Over 60 positions
    /// that is a factor of 0.832^60 = 1.6e-5, less the rise of the (1 - Pr(same)) term,
    /// 0.405 / 0.285 = 1.42, and the run E-value falls from 7.5 (not significant) to
    /// 1.7e-4 (called significant), though it is still a chance match. Its Karlin-Altschul
    /// E-value, which `region_evalue` reports when regions are extended, is 1,071 with the
    /// fit notebook 344 made under `region` (K 0.0008, r_database 0.738). Under `region`
    /// itself this region has no Karlin-Altschul E-value (Pr(same) 0.715 is past 2/3), and
    /// a fit made under `region-scaled` can have another r_database: with the same K,
    /// r_database 1.0 gives 39 and 1.3 gives 0.89, which would call it. A region gets a
    /// Karlin-Altschul E-value only when its lambda is positive, which at mismatch penalty
    /// 2 needs Pr(same) below 2/3, and there is a fit: elastin's decoy against FMN2 has
    /// Pr(same) 0.714 and none, so its `region_evalue` is its run E-value times the step
    /// factor, not significant only because the run E-value is large:
    ///
    /// ```text
    /// step factor  = (1 - 0.7136) / ln(1 / 0.7136) = 0.84877
    /// region_evalue = 37,850.29 x 0.84877            = 32,126.2
    /// ```
    #[test]
    fn region_scaled_calls_the_dspp_low_complexity_decoy_by_its_run_evalue() -> Result<()> {
        let scaled =
            |s: &mut ProteinSearcher| s.set_pr_same_scope(PrSameScope::RegionScaled).unwrap();
        let dspp_ka_evalue_at = |r_database: f64| -> Result<Option<f64>> {
            let (dspp, _) = nb344_regions(|s| {
                scaled(s);
                s.set_extension(Some(ExtensionParams {
                    scoring: ExtensionScoring { mismatch_penalty: 2.0, xdrop: 8.0 },
                    ka: Some(KaParams { k: NB344_KA.k, r_database }),
                    chain_max_gap: 0,
                    chain_max_shift: 0,
                }));
            })?;
            Ok(dspp.ka_evalue)
        };
        // Pinned from this test's own run; with K fixed, E falls by e^(-0.262 lambda S)
        // from r_database 0.738 to 1.0, so the three values share one lambda S (12.6).
        let at_1_0 = dspp_ka_evalue_at(1.0)?.unwrap();
        let at_1_3 = dspp_ka_evalue_at(1.3)?.unwrap();
        assert_relative_eq!(at_1_0, 39.25259559889198, max_relative = 1e-9);
        assert_relative_eq!(at_1_3, 0.8908427707043531, max_relative = 1e-9);
        let (dspp, eln) = nb344_regions(scaled)?;
        assert_relative_eq!(dspp.pr_same.unwrap(), 0.5946443836869596, epsilon = 1e-12);
        assert_relative_eq!(dspp.run_evalue.unwrap(), 1.7259507283101446e-4, max_relative = 1e-9);
        let at_0_738 = dspp.ka_evalue.unwrap();
        assert_relative_eq!(at_0_738, 1070.7477556862211, max_relative = 1e-9);
        // The one lambda S from 0.738 to 1.0 also takes 1.0 to 1.3.
        let lambda_s = (at_0_738 / at_1_0).ln() / (1.0 - NB344_KA.r_database);
        assert_relative_eq!(at_1_3, at_1_0 * (-(1.3 - 1.0) * lambda_s).exp(), max_relative = 1e-9);
        assert_eq!(dspp.evalue, dspp.ka_evalue);
        assert_relative_eq!(eln.pr_same.unwrap(), 0.7136159417481317, epsilon = 1e-12);
        assert_relative_eq!(eln.run_evalue.unwrap(), 37850.29004315043, max_relative = 1e-9);
        assert_eq!(eln.ka_evalue, None);
        assert_relative_eq!(eln.evalue.unwrap(), 32126.22081462186, max_relative = 1e-9);
        assert_eq!(eln.evalue_source, Some(EvalueSource::RunStep));
        Ok(())
    }

    /// The longest run between notebook 344's elastin decoy and FMN2 in an exact search
    /// (no extension) at k = 19, with human-proteome sizes as in `nb344_regions`.
    fn eln_fmn2_exact_best_run(scope: PrSameScope) -> Result<(MatchedRegion, String)> {
        let temp_dir = TempDir::new()?;
        let index = ProteomeIndex::new(temp_dir.path().join("t"), 19, 1, "hp_lehninger2", true)?;
        index.process_fasta(NB344_TARGETS_FASTA, 0, DEFAULT_BATCH_SIZE)?;
        let mut searcher = ProteinSearcher::new(index)?;
        searcher.set_extension(None);
        searcher.db_n_residues = NB344_HUMAN_RESIDUES;
        searcher.stats.total_signatures = NB344_HUMAN_PROTEINS;
        searcher.set_pr_same_scope(scope)?;
        let query_index =
            ProteomeIndex::new(temp_dir.path().join("q"), 19, 1, "hp_lehninger2", true)?;
        query_index.process_fasta(NB344_DECOYS_FASTA, 0, DEFAULT_BATCH_SIZE)?;
        query_index.load_state()?;
        let queries: Vec<ProteinSketch> =
            query_index.get_signatures().iter().map(|e| e.value().clone()).collect();
        let results = searcher.search(&queries, &SearchFilters::default())?;
        let pair = results
            .iter()
            .find(|r| r.query_name.starts_with("P15502__") && r.target_name.contains("FMN2_HUMAN"))
            .ok_or_else(|| anyhow::anyhow!("no elastin decoy x FMN2 pair"))?;
        let best = pair.matched_regions.iter().max_by_key(|r| r.run_length).unwrap().clone();
        let seq = best.moltype_seq.clone();
        Ok((best, seq))
    }

    /// In an exact search (no extension) the elastin decoy's longest run against FMN2 is not
    /// the extended region of `nb344_regions` (FMN2 870, 1-based). It is 60 positions
    /// starting at FMN2 1119 (1-based), 59 hydrophobic and 1 polar (h: AFGILMPVWY):
    ///
    /// ```text
    /// ELN decoy    45  FPGGVLPGAGAAPGGLGVLGVVGAAAAAAD  74
    ///                  hhhhhhhhhhhhhhhhhhhhhhhhhhhhhp
    ///                  ||||||||||||||||||||||||||||||
    ///                  hhhhhhhhhhhhhhhhhhhhhhhhhhhhhp
    /// FMN2       1119  PPPPPLPGAGIPPPPPLPGAGIPPPPPLPR  1148
    ///
    /// ELN decoy    75  AAGGFGLPGAGAAGLLGVGAAAGPGLGVGI  104
    ///                  hhhhhhhhhhhhhhhhhhhhhhhhhhhhhh
    ///                  ||||||||||||||||||||||||||||||
    ///                  hhhhhhhhhhhhhhhhhhhhhhhhhhhhhh
    /// FMN2       1149  VGIPPPPPLPGAGIPPPPPLPGAGIPPPPP  1178
    /// ```
    /// `region` gives it a run
    /// E-value of 518, not significant; `region-scaled` gives 0.50, which calls this chance
    /// match significant; `region-length-scaled` gives 337, not significant. By hand, with L = 60, the decoy's m = 786 residues and the
    /// human-proteome n = 11,395,293 and n_targets = 20,600 of `nb344_regions`:
    ///
    /// ```text
    /// E_run = p^60 x ((1 - p) x 786 x 11,395,293 + 20,600 x 785 + 11,395,293)
    /// region         p = 0.7764515430454585  E_run = 517.98785  x 0.8835172545483280 = 457.65120
    /// region-scaled  p = 0.6878699013880513  E_run = 0.5024854  x 0.8342254813954585 = 0.4191861
    /// region-length-scaled  p = 0.7705952970898058  E_run = 337.38008  x 0.8803215262366119 = 297.00294
    /// ```
    ///
    /// The step factor is (1 - p) / ln(1 / p).
    #[test]
    fn eln_fmn2_exact_run_under_each_region_rule() -> Result<()> {
        let (region, seq) = eln_fmn2_exact_best_run(PrSameScope::Region)?;
        assert_eq!((region.start, region.target_start, region.run_length), (44, 1118, 60));
        assert_eq!(seq.bytes().filter(|&c| c == b'h').count(), 59);
        assert_eq!(seq.bytes().filter(|&c| c == b'p').count(), 1);
        assert_relative_eq!(region.pr_same.unwrap(), 0.776_451_543_045_458_5, max_relative = 1e-12);
        assert_relative_eq!(region.run_evalue.unwrap(), 517.9878507024121, max_relative = 1e-9);
        let (scaled, _) = eln_fmn2_exact_best_run(PrSameScope::RegionScaled)?;
        assert_eq!((scaled.start, scaled.target_start, scaled.run_length), (44, 1118, 60));
        assert_relative_eq!(scaled.pr_same.unwrap(), 0.687_869_901_388_051_3, max_relative = 1e-12);
        assert_relative_eq!(scaled.run_evalue.unwrap(), 0.5024853931426377, max_relative = 1e-9);
        // region_evalue is the run E-value times the step factor: 457.7 and 0.419.
        assert_relative_eq!(region.evalue.unwrap(), 457.651_203_741_984_3, max_relative = 1e-9);
        assert_relative_eq!(scaled.evalue.unwrap(), 0.419_186_118_988_603_2, max_relative = 1e-9);
        let (length_scaled, _) = eln_fmn2_exact_best_run(PrSameScope::RegionLengthScaled)?;
        // region-length-scaled keeps this chance run not significant: 337 and 297.
        assert_relative_eq!(
            length_scaled.pr_same.unwrap(),
            0.770_595_297_089_805_8,
            max_relative = 1e-12
        );
        assert_relative_eq!(
            length_scaled.run_evalue.unwrap(),
            337.380_077_761_793_8,
            max_relative = 1e-9
        );
        assert_relative_eq!(
            length_scaled.evalue.unwrap(),
            297.002_944_977_089_1,
            max_relative = 1e-9
        );
        Ok(())
    }

    /// The two ends of `region_pr_same_length_scaled`, on DSPP's and TBC1D10B's whole-protein
    /// shares rounded to 15% and 53% hydrophobic. Rounded, the two compositions overlap by
    /// 0.835, not the real pair's 0.832, so 0.795 here is not comparable with the 0.595 of
    /// `region_scaled_calls_the_dspp_low_complexity_decoy_by_its_run_evalue`. A region with
    /// no agreeing position rests on the proteins alone and gets their Pr(same),
    /// 0.15 x 0.53 + 0.85 x 0.47 = 0.479. A region of 1,000 agreeing polar positions rests
    /// on itself, with alpha 4 (2 classes present in both proteins):
    ///
    /// ```text
    /// length-scaled  = 0.9511018599599059 x 0.8354281133693019^(4 / 1004) = 0.9504207551380062
    /// region-scaled  = 0.9511018599599059 x 0.8354281133693019             = 0.7945772324883382
    /// ```
    ///
    /// where 0.9511 is `region_pr_same`'s value for the region and 0.8354 the overlap.
    #[test]
    fn region_length_scaled_runs_from_the_proteins_value_to_the_regions() -> Result<()> {
        let (p, q) = ([0.15_f64, 0.85], [0.53_f64, 0.47]);
        let pr_same = p[0] * q[0] + p[1] * q[1];
        let mut agree_shares = [0.0; 256];
        agree_shares[b'h' as usize] = p[0] * q[0] / pr_same;
        agree_shares[b'p' as usize] = p[1] * q[1] / pr_same;
        let overlap = ((p[0] * q[0]).sqrt() + (p[1] * q[1]).sqrt()).powi(2);
        let pair = PairClasses { pr_same, agree_shares, n_classes: 2, overlap };
        let mut region = nb344_regions(|_| {})?.0;
        (region.start, region.end, region.target_start) = (0, 1000, 0);
        let (polar, hydrophobic) = (vec![b'p'; 1000], vec![b'h'; 1000]);
        // No position agrees: the whole proteins' value.
        let none = region_pr_same_length_scaled(&polar, &hydrophobic, &region, &pair).unwrap();
        assert_relative_eq!(none, pr_same, epsilon = 1e-12);
        assert_relative_eq!(none, 0.479, epsilon = 1e-12);
        // 1,000 agreeing polar positions.
        let all = region_pr_same_length_scaled(&polar, &polar, &region, &pair).unwrap();
        let plain = region_pr_same(&polar, &polar, &region, &pair).unwrap();
        assert_relative_eq!(all, plain * overlap.powf(4.0 / 1004.0), epsilon = 1e-12);
        let scaled = region_pr_same_scaled(&polar, &polar, &region, &pair).unwrap();
        assert_relative_eq!(plain, 0.9511018599599059, epsilon = 1e-12);
        assert_relative_eq!(overlap, 0.8354281133693019, epsilon = 1e-12);
        assert_relative_eq!(all, 0.9504207551380062, epsilon = 1e-12);
        assert_relative_eq!(scaled, 0.7945772324883382, epsilon = 1e-12);
        Ok(())
    }

    /// The same two decoys under `region-length-scaled`, which applies the overlap only as
    /// far as the count rests on the whole proteins: Pr(same) is `region`'s value times
    /// overlap^(alpha / (A + alpha)), with A the region's agreeing positions and alpha 4
    /// (2 pseudo-counts for each of the 2 classes present in both proteins). The overlap is
    /// `region-scaled`'s value divided by `region`'s.
    ///
    /// ```text
    ///            region Pr(same)      overlap             A    share     Pr(same)
    /// DSPP       0.7146514485083685   0.832076090978491   60   4 / 64    0.7064874777015739
    /// elastin    0.805513074484116    0.8859147844436429  358  4 / 362   0.804435614145007
    /// ```
    ///
    /// DSPP's overlap of 0.832 becomes 0.989, and its run E-value is 3.9 against `region`'s
    /// 7.5: not significant, where `region-scaled` gave 1.7e-4. Elastin's 407 positions
    /// hold 49 mismatches, so 358 agree and the overlap of 0.886 becomes 0.9987. Its longest
    /// run is 33, so its run E-value moves from `region`'s 1,406,867 by
    /// (0.80444 / 0.80551)^33 x (1 - 0.80444) / (1 - 0.80551) = 0.957 x 1.0055 = 0.962
    /// (0.96201 with the diagonals term, which does not depend on Pr(same)) to 1,353,418.
    /// Neither region has a Karlin-Altschul E-value, so the `region_evalue` a user cuts on is
    /// the run E-value times the step factor, (1 - Pr(same)) / ln(1 / Pr(same)):
    ///
    /// ```text
    ///            step factor                              region_evalue
    /// DSPP       (1 - 0.70649) / ln(1 / 0.70649) = 0.84476   3.87874 x 0.84476   = 3.2766
    /// elastin    (1 - 0.80444) / ln(1 / 0.80444) = 0.89867   1,353,418 x 0.89867 = 1,216,282
    /// ```
    ///
    /// DSPP stays above 1, so it is not called at E <= 1.
    /// The DSPP region drawn residue by residue, and both decoys under `region`, `pair`
    /// and SEG: `docs/images/region_pr_same_nb344.png`.
    #[test]
    fn region_length_scaled_does_not_call_the_low_complexity_decoys() -> Result<()> {
        let (dspp, eln) =
            nb344_regions(|s| s.set_pr_same_scope(PrSameScope::RegionLengthScaled).unwrap())?;
        let (dspp_region, eln_region) = nb344_regions(|_| {})?;
        assert_relative_eq!(dspp_region.pr_same.unwrap(), 0.7146514485083685, epsilon = 1e-12);
        assert_relative_eq!(eln_region.pr_same.unwrap(), 0.805513074484116, epsilon = 1e-12);
        assert_relative_eq!(
            eln_region.run_evalue.unwrap(),
            1406866.5099370966,
            max_relative = 1e-9
        );
        assert_eq!((eln.length, eln.n_mismatches, eln.run_length), (407, 49, 33));
        // 0.7146514485083685 x 0.832076090978491^(4 / 64)
        assert_relative_eq!(dspp.pr_same.unwrap(), 0.7064874777015739, epsilon = 1e-12);
        assert_relative_eq!(dspp.run_evalue.unwrap(), 3.8787432182907358, max_relative = 1e-9);
        assert_eq!(dspp.ka_evalue, None);
        // 0.805513074484116 x 0.8859147844436429^(4 / 362)
        assert_relative_eq!(eln.pr_same.unwrap(), 0.804435614145007, epsilon = 1e-12);
        assert_relative_eq!(eln.run_evalue.unwrap(), 1353417.9321745709, max_relative = 1e-9);
        assert_eq!(eln.ka_evalue, None);
        // region_evalue: the run E-value times the step factor.
        assert_relative_eq!(dspp.evalue.unwrap(), 3.276616364918453, max_relative = 1e-9);
        assert_eq!(dspp.evalue_source, Some(EvalueSource::RunStep));
        assert!(dspp.evalue.unwrap() > 1.0);
        assert_relative_eq!(eln.evalue.unwrap(), 1216281.6894966443, max_relative = 1e-9);
        assert_eq!(eln.evalue_source, Some(EvalueSource::RunStep));
        Ok(())
    }

    /// Folder, relative to the crate root, for the tables `scripts/plot_region_pr_same_nb344.py`
    /// draws.
    const PR_SAME_FIGURE_DATA_DIR: &str = "docs/images/region_pr_same_nb344";

    /// Writes `examples.tsv` behind `docs/images/region_pr_same_nb344.png`. Run by hand:
    ///
    /// ```text
    /// cargo test --no-default-features --lib write_region_pr_same_figure_data -- --ignored
    /// cargo test --no-default-features --lib write_region_pr_same_decoy_data -- --ignored
    /// python scripts/plot_region_pr_same_nb344.py
    /// ```
    #[test]
    #[ignore = "writes figure data into docs/images; run by hand"]
    fn write_region_pr_same_figure_data() -> Result<()> {
        std::fs::create_dir_all(PR_SAME_FIGURE_DATA_DIR)?;
        let path = Path::new(PR_SAME_FIGURE_DATA_DIR).join("examples.tsv");
        std::fs::write(path, nb344_example_table()?)?;
        Ok(())
    }

    /// The checks of `nb344_examples_under_each_pr_same_rule`, and the table of what each rule
    /// gave: one row per case and rule, `NA` where there is no value.
    ///
    /// Where the four Karlin-Altschul E-values pinned below come from. Every search is
    /// hp_lehninger2 at mismatch penalty 2 and give-up margin 8, with notebook 344's fit given
    /// by hand (K 0.0008, r_database 0.738; the fit was made under `region`) and the human
    /// proteome's n = 11,395,293 residues. The E-value is K m n e^(-lambda S), with
    /// S = matches - 2 x mismatches, and lambda the Karlin-Altschul root at the region's
    /// Pr(same) and penalty 2 times r_database. Each was printed by this test and checked by
    /// hand from these inputs:
    ///
    /// ```text
    /// case (rule)                     k   m     S    Pr(same)  lambda  K m n         E-value
    /// DSPP decoy x TBC1D10B (pair)    19  1301   60  0.4774    0.4038  1.1860e7      3.5685e-4
    /// ELN decoy x FMN2 (pair)         19  786   260  0.5647    0.2183  7.1654e6      1.6133e-18
    /// CED-9 x BCL2 (pair)             15  280    20  0.5024    0.3501  2.5525e6      2324.7
    /// CED-9 x BCL2 (region)           15  280    20  0.5135    0.3263  2.5525e6      3736.9
    /// ```
    ///
    /// m is the query's length: the DSPP decoy 1,301 residues, the elastin decoy 786, CED-9
    /// 280. The DSPP region is 60 positions with no mismatch; the elastin region 407 with 49
    /// (358 - 98 = 260); the CED-9/BCL2 region 26 with 2 (24 - 4 = 20). For example
    /// 1.1860e7 x e^(-0.403782 x 60) = 3.5685e-4 (the table rounds lambda to 4 places, too
    /// few for the E-value's 5 figures).
    fn nb344_example_table() -> Result<String> {
        let (dspp_pair, eln_pair) = nb344_regions(use_pair)?;
        let (dspp_region, eln_region) = nb344_regions(|_| {})?;
        check_nb344_decoys_under_pair(&dspp_pair, &eln_pair);
        check_nb344_decoys_under_region(&dspp_region, &eln_region);
        // With SEG neither decoy has a region against its target.
        assert!(nb344_regions(use_pair_with_seg).is_err_and(|e| e.to_string().contains("no ")));
        let bcl2_pair = ced9_bcl2_region(&use_pair)?;
        let bcl2_region = ced9_bcl2_region(&|s: &mut ProteinSearcher| {
            s.set_pr_same_scope(PrSameScope::Region).unwrap()
        })?;
        let bcl2_seg = ced9_bcl2_region(&use_pair_with_seg)?;
        check_ced9_bcl2(&bcl2_pair, &bcl2_region, &bcl2_seg);
        let (dspp, eln, ced9) = ("DSPP decoy x TBC1D10B", "ELN decoy x FMN2", "CED-9 x BCL2");
        Ok(nb344_tsv(&[
            (dspp, "pair", Some(&dspp_pair)),
            (dspp, "region", Some(&dspp_region)),
            (dspp, "pair + SEG", None),
            (eln, "pair", Some(&eln_pair)),
            (eln, "region", Some(&eln_region)),
            (eln, "pair + SEG", None),
            (ced9, "pair", Some(&bcl2_pair)),
            (ced9, "region", Some(&bcl2_region)),
            (ced9, "pair + SEG", Some(&bcl2_seg)),
        ]))
    }

    /// Count Pr(same) from the two whole proteins (`pair`).
    fn use_pair(searcher: &mut ProteinSearcher) {
        searcher.set_pr_same_scope(PrSameScope::Pair).unwrap();
    }

    /// `use_pair` with SEG masking.
    fn use_pair_with_seg(searcher: &mut ProteinSearcher) {
        use_pair(searcher);
        searcher.set_seg_mask(true);
    }

    /// The two notebook 344 decoys under `pair`: what notebook 344 reported for them, and
    /// their Karlin-Altschul E-values (from the table on `nb344_example_table`).
    fn check_nb344_decoys_under_pair(dspp: &MatchedRegion, eln: &MatchedRegion) {
        assert_relative_eq!(dspp.pr_same.unwrap(), 0.477, epsilon = 5e-4);
        assert_relative_eq!(dspp.run_evalue.unwrap(), 4.19e-10, max_relative = 1e-2);
        assert_eq!((eln.end, eln.n_mismatches), (452, 49));
        assert_relative_eq!(eln.pr_same.unwrap(), 0.565, epsilon = 5e-4);
        // Both have a positive lambda, so their region_evalue is the Karlin-Altschul
        // E-value and the step factor does not touch it: both called.
        for (region, evalue) in [(dspp, 3.5685e-4), (eln, 1.6133e-18)] {
            assert_eq!(region.evalue_source, Some(EvalueSource::Ka));
            assert_relative_eq!(region.evalue.unwrap(), evalue, max_relative = 1e-4);
        }
    }

    /// The two notebook 344 decoys under `region`: neither is significant. This search
    /// extends, but both regions' Pr(same) is above 2/3, the most at which mismatch penalty
    /// 2 leaves a positive lambda, so neither has a Karlin-Altschul E-value, and
    /// region_evalue is the run E-value times the step factor (`EvalueSource::RunStep`).
    ///
    /// Pr(same) is `region_pr_same`: 1 / (sqrt f_h + sqrt f_p)^2, with
    /// f_c = (a_c + 4 s_c) / (A + 4), a_c the region's agreeing positions in class c, A their
    /// sum, 4 pseudo-counts (2 for each of the 2 classes), and s_c the share of class c the
    /// whole proteins predict for an agreeing position, p_c q_c / (p_h q_h + p_p q_p):
    ///
    /// ```text
    /// case                    query h      target h      s_h      a_h  a_p  Pr(same)
    /// DSPP decoy x TBC1D10B   193 of 1301  430 of 808    0.16538    2   58  0.71465
    /// ELN decoy x FMN2        691 of 786   1008 of 1722  0.91126  353    5  0.80551
    /// ```
    ///
    /// For the DSPP decoy, f_h = (2 + 4 x 0.16538) / 64 = 0.041586 and f_p = 0.95841, so
    /// Pr(same) = 1 / (0.20393 + 0.97899)^2 = 0.71465. The elastin decoy's region is 407
    /// positions long, 358 of them agreeing, and its run length L is 33.
    ///
    /// The rest follows from Pr(same) with the run E-value,
    /// ((1 - Pr(same)) m n + targets (m - 1) + n) Pr(same)^L, with n = 11,395,293 residues
    /// and 20,600 targets (`nb344_regions`), and the step factor
    /// (1 - Pr(same)) / ln(1 / Pr(same)):
    ///
    /// ```text
    /// case                    m     L   Pr(same)  run E-value  step factor  region_evalue
    /// DSPP decoy x TBC1D10B   1301  60  0.71465   7.5151       0.84935      6.3830
    /// ELN decoy x FMN2        786   33  0.80551   1.4069e6     0.89925      1.2651e6
    /// ```
    ///
    /// For the elastin decoy, (0.19449 x 786 x 11,395,293 + 20,600 x 785 + 11,395,293)
    /// = 1.7695e9 starts, times 0.80551^33 = 7.9505e-4, gives 1.4069e6.
    fn check_nb344_decoys_under_region(dspp: &MatchedRegion, eln: &MatchedRegion) {
        for region in [dspp, eln] {
            assert_eq!(region.ka_evalue, None);
            assert_eq!(region.evalue_source, Some(EvalueSource::RunStep));
        }
        assert_relative_eq!(dspp.pr_same.unwrap(), 0.714_651_448_508_368_5, max_relative = 1e-12);
        assert_relative_eq!(dspp.evalue.unwrap(), 6.382_992_933_198_346, max_relative = 1e-9);
        assert_relative_eq!(eln.pr_same.unwrap(), 0.805_513_074_484_116, max_relative = 1e-12);
        assert_relative_eq!(eln.run_evalue.unwrap(), 1.406_866_509_937_097e6, max_relative = 1e-9);
        assert_relative_eq!(eln.evalue.unwrap(), 1.265_130_380_833_768e6, max_relative = 1e-9);
    }

    /// CED-9 against BCL2 (k = 15), a real match in ordinary sequence: its longest region
    /// under the rule `configure` sets, with notebook 344's extension settings and fit and
    /// the human proteome's sizes, as in `nb344_regions`.
    fn ced9_bcl2_region(configure: &dyn Fn(&mut ProteinSearcher)) -> Result<MatchedRegion> {
        let temp_dir = TempDir::new()?;
        let index = ProteomeIndex::new(temp_dir.path().join("t"), 15, 1, "hp_lehninger2", true)?;
        index.process_fasta(TEST_FASTA_GZ, 0, DEFAULT_BATCH_SIZE)?;
        let mut searcher = ProteinSearcher::new(index)?;
        searcher.set_extension(Some(ExtensionParams {
            scoring: ExtensionScoring { mismatch_penalty: 2.0, xdrop: 8.0 },
            ka: Some(NB344_KA),
            chain_max_gap: 0,
            chain_max_shift: 0,
        }));
        searcher.db_n_residues = NB344_HUMAN_RESIDUES;
        searcher.stats.total_signatures = NB344_HUMAN_PROTEINS;
        configure(&mut searcher);
        let query_index =
            ProteomeIndex::new(temp_dir.path().join("q"), 15, 1, "hp_lehninger2", true)?;
        query_index.process_fasta(TEST_CED9_FASTA, 0, DEFAULT_BATCH_SIZE)?;
        query_index.load_state()?;
        let query = query_index.get_signatures().iter().next().unwrap().value().clone();
        let results = searcher.search(std::slice::from_ref(&query), &SearchFilters::default())?;
        let bcl2 = results.iter().find(|r| r.target_name.contains("BCL2_HUMAN")).unwrap();
        Ok(bcl2.matched_regions.iter().max_by_key(|r| r.run_length).unwrap().clone())
    }

    /// CED-9/BCL2 under `pair`, `region` and `pair` with SEG: Karlin-Altschul E-values
    /// under both rules, 2,325 from the whole proteins and 3,737 from the region, where
    /// Pr(same) rises from 0.502 to 0.514 (from the table on `nb344_example_table`), and
    /// SEG leaves it alone.
    fn check_ced9_bcl2(pair: &MatchedRegion, region: &MatchedRegion, seg: &MatchedRegion) {
        assert_eq!((pair.length, pair.run_length), (26, 19));
        for (r, evalue) in [(pair, 2324.7), (region, 3736.9)] {
            assert_eq!(r.evalue_source, Some(EvalueSource::Ka));
            assert_relative_eq!(r.evalue.unwrap(), evalue, max_relative = 1e-4);
        }
        assert_eq!(seg.evalue, pair.evalue);
    }

    /// The table `write_region_pr_same_figure_data` saves: a header and one row per case
    /// and rule, `NA` where there is no value or, with no region, no region.
    fn nb344_tsv(rows: &[(&str, &str, Option<&MatchedRegion>)]) -> String {
        let fmt = |x: Option<f64>| x.map_or("NA".to_string(), |v| format!("{v:.4e}"));
        let mut table = String::from(
            "case\trule\tpr_same\trun_length\tlength\trun_evalue\tka_evalue\tevalue\n",
        );
        for (case, rule, region) in rows {
            table += &match region {
                Some(r) => format!(
                    "{case}\t{rule}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                    fmt(r.pr_same),
                    r.run_length,
                    r.length,
                    fmt(r.run_evalue),
                    fmt(r.ka_evalue),
                    fmt(r.evalue)
                ),
                None => format!("{case}\t{rule}\tNA\t0\t0\tNA\tNA\tNA\n"),
            };
        }
        table
    }

    /// What each rule costs: the 500 dipeptide-shuffled decoys of the 25 BCL-2-like
    /// proteins searched against those 25, with notebook 344's extension settings at hp k=8,
    /// under each rule. Prints the median of 7 timed searches per rule. Ignored by default;
    /// run with `cargo test --release -- --ignored time_each_pr_same_rule --nocapture`.
    #[test]
    #[ignore = "timing run, not a check; run by hand with --release"]
    fn time_each_pr_same_rule() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let index = ProteomeIndex::new(temp_dir.path().join("t"), 8, 1, "hp_lehninger2", true)?;
        index.process_fasta(TEST_FASTA_GZ, 0, DEFAULT_BATCH_SIZE)?;
        let mut searcher = ProteinSearcher::new(index)?;
        searcher.set_extension(Some(ExtensionParams {
            scoring: ExtensionScoring { mismatch_penalty: 2.0, xdrop: 8.0 },
            ka: Some(NB344_KA),
            chain_max_gap: 0,
            chain_max_shift: 0,
        }));
        let query_index =
            ProteomeIndex::new(temp_dir.path().join("q"), 8, 1, "hp_lehninger2", true)?;
        query_index.process_fasta(TEST_DECOYS_2MER_GZ, 0, DEFAULT_BATCH_SIZE)?;
        query_index.load_state()?;
        let queries: Vec<ProteinSketch> =
            query_index.get_signatures().iter().map(|e| e.value().clone()).collect();
        let rules: [(&str, PrSameScope, bool); 3] = [
            ("pair", PrSameScope::Pair, false),
            ("region", PrSameScope::Region, false),
            ("pair + SEG", PrSameScope::Pair, true),
        ];
        let mut medians = Vec::new();
        for (name, scope, seg) in rules {
            searcher.set_pr_same_scope(scope)?;
            searcher.set_seg_mask(seg);
            let mut times = Vec::new();
            let mut n_regions = 0;
            for _ in 0..7 {
                let start = std::time::Instant::now();
                let results = searcher.search(&queries, &SearchFilters::default())?;
                times.push(start.elapsed().as_secs_f64());
                n_regions = results.iter().map(|r| r.matched_regions.len()).sum::<usize>();
            }
            times.sort_by(f64::total_cmp);
            medians.push(times[3]);
            println!(
                "time_rule\t{name}\t{} queries\t{n_regions} regions\tmedian {:.4} s\tmin {:.4} s",
                queries.len(),
                times[3],
                times[0]
            );
        }
        println!(
            "time_rule\tregion / pair {:.3}\tSEG / pair {:.3}",
            medians[1] / medians[0],
            medians[2] / medians[0]
        );
        Ok(())
    }

    /// The same 5 shared k-mers that read as a weak whole-protein match (containment ~0.019
    /// against CED9's 266 k-mers) are the entire signal inside their own 19aa region. Runs a
    /// real database search (needed for the region's database frequencies) and recomputes the
    /// region's expected shared k-mer count and TF-IDF by hand from the searcher's own
    /// background frequencies, restricted to the region's span, rather than trusting the same
    /// code path that produced them.
    #[test]
    fn test_region_expectation_independently_recomputed() -> Result<()> {
        let ksize = 15;
        let scaled = 1;
        let moltype = "hp_lehninger2";

        let temp_dir = TempDir::new()?;
        let target_index_path = temp_dir.path().join("target_index");
        let target_index = ProteomeIndex::new(&target_index_path, ksize, scaled, moltype, true)?;
        target_index.process_fasta(TEST_FASTA_GZ, 0, DEFAULT_BATCH_SIZE)?;
        let searcher = ProteinSearcher::new(target_index)?;

        let query_index_path = temp_dir.path().join("query_index");
        let query_index = ProteomeIndex::new(&query_index_path, ksize, scaled, moltype, true)?;
        query_index.process_fasta(TEST_CED9_FASTA, 0, DEFAULT_BATCH_SIZE)?;
        query_index.load_state()?;
        let query_signatures: Vec<_> =
            query_index.get_signatures().iter().map(|entry| entry.value().clone()).collect();

        let results = searcher.search(&query_signatures, &SearchFilters::default())?;
        let bcl2_result = results
            .iter()
            .find(|r| r.target_name.contains("BCL2_HUMAN"))
            .expect("Should find BCL2_HUMAN in results");

        // Matches the sourmash-verified BCL2_CED9_K15 constants (see BCL2_CED9_K15 above):
        // 5 shared k-mers, whole-protein containment ~0.019 - a real, weak-looking match.
        assert_eq!(bcl2_result.n_intersecting_hashes, 5);
        assert_relative_eq!(bcl2_result.containment, 0.018796992481203006, epsilon = 1e-9);

        let region = bcl2_result
            .matched_regions
            .iter()
            .find(|r| r.subseq == "QCPMSYGRLIGLISFGGFV")
            .expect("Should find the landmark region");
        assert_eq!(region.length - ksize + 1, 5, "region should account for all 5 shared k-mers");

        // Recompute expected_shared_kmers by hand: sum db_frequency[h]/total_signatures over
        // every retained query k-mer position inside the region's own span - independent of
        // compare()'s implementation, using only the searcher's public stats().
        let stats = searcher.stats();
        let query_sketch = &query_signatures[0];
        let window_end = (region.end as usize).saturating_sub(ksize as usize) + 1;
        let expected_by_hand: f64 = query_sketch
            .kmer_positions()
            .iter()
            .map(|(hashval, positions)| {
                let freq = stats.kmer_frequency(*hashval).unwrap_or(1) as f64
                    / stats.total_signatures as f64;
                let n_in_region = positions
                    .iter()
                    .filter(|&&p| p >= region.start as usize && p < window_end)
                    .count();
                freq * n_in_region as f64
            })
            .sum();
        assert_relative_eq!(region.expected_shared_kmers, expected_by_hand, epsilon = 1e-12);

        // Region TF-IDF by hand over the same window: sum ln(N / freq[h]) per retained
        // k-mer position inside the region, and its per-k-mer mean over the 5 shared k-mers.
        // Every window of an exact run is shared with one reading, so this is the sum over
        // shared windows that compare() takes.
        let tfidf_by_hand: f64 = query_sketch
            .kmer_positions()
            .iter()
            .map(|(hashval, positions)| {
                let idf = (stats.total_signatures as f64
                    / stats.kmer_frequency(*hashval).unwrap_or(1) as f64)
                    .ln();
                let n_in_region = positions
                    .iter()
                    .filter(|&&p| p >= region.start as usize && p < window_end)
                    .count();
                idf * n_in_region as f64
            })
            .sum();
        assert_relative_eq!(region.tfidf, tfidf_by_hand, epsilon = 1e-12);
        assert_relative_eq!(region.mean_idf, tfidf_by_hand / 5.0, epsilon = 1e-12);
        // Pinned values for this fixture (N = 25 signatures): 5 shared k-mers whose database
        // frequencies are a mix of 1 and more than 1, so the mean IDF sits below ln(25) = 3.22.
        assert_relative_eq!(region.tfidf, 10.326058128547245, epsilon = 1e-12);
        assert_relative_eq!(region.mean_idf, 2.0652116257094493, epsilon = 1e-12);

        Ok(())
    }

    /// region_search_space, db_n_targets, db_n_kmers, and run_n_queries are reported as
    /// separate columns rather than multiplied into the p-value, so a hit's reported
    /// significance never shifts depending on what else was in the same search run. Checks
    /// that each column counts what it claims, and that running the same query alone leaves
    /// its expectations, E-values and region_search_space unchanged: only run_n_queries moves.
    #[test]
    fn test_multiplicity_components_are_reported_separately() -> Result<()> {
        let ksize = 12;
        let scaled = 1;
        let moltype = "hp_lehninger2";

        let temp_dir = TempDir::new()?;
        let target_index_path = temp_dir.path().join("target_index");
        let target_index = ProteomeIndex::new(&target_index_path, ksize, scaled, moltype, true)?;
        target_index.process_fasta(TEST_FASTA_GZ, 0, DEFAULT_BATCH_SIZE)?;
        let searcher = ProteinSearcher::new(target_index)?;

        let (ced9_name, ced9_sequence) = read_first_fasta_record(TEST_CED9_FASTA)?;
        let (bcl2_name, bcl2_sequence) = read_first_fasta_record(TEST_BLC2_FASTA)?;
        let ced9 = ProteinSketch::from_protein_sequence(
            &ced9_name,
            &ced9_sequence,
            ksize,
            scaled,
            moltype,
        )?;
        let bcl2 = ProteinSketch::from_protein_sequence(
            &bcl2_name,
            &bcl2_sequence,
            ksize,
            scaled,
            moltype,
        )?;

        let two_query_run = searcher.search(&[ced9.clone(), bcl2], &SearchFilters::default())?;
        let paired = two_query_run
            .iter()
            .find(|r| r.query_name.contains("CED9") && r.target_name.contains("BCL2_HUMAN"))
            .expect("CED9 query should match BCL2 target");

        // TEST_FASTA_GZ holds 25 signatures, and every k-mer occurrence across them is counted.
        assert_eq!(paired.db_n_targets, 25);
        assert_eq!(paired.db_n_kmers, searcher.stats().kmer_protein_index.n_kmer_protein_pairs());
        assert_eq!(paired.run_n_queries, 2);
        // Candidate region start positions in CED9: len - k + 1.
        assert_eq!(paired.region_search_space, ced9_sequence.len() - ksize as usize + 1);

        // Rerunning the same query on its own must not change what the hit itself means.
        let solo_run = searcher.search(&[ced9], &SearchFilters::default())?;
        let solo = solo_run
            .iter()
            .find(|r| r.query_name.contains("CED9") && r.target_name.contains("BCL2_HUMAN"))
            .expect("CED9 query should match BCL2 target when run alone");

        assert_eq!(solo.run_n_queries, 1, "only the run-level count should move");
        assert_eq!(solo.region_search_space, paired.region_search_space);
        assert_eq!(solo.db_n_targets, paired.db_n_targets);
        assert_relative_eq!(
            solo.query_expected_shared_kmers,
            paired.query_expected_shared_kmers,
            epsilon = 1e-12
        );
        assert_eq!(solo.matched_regions.len(), paired.matched_regions.len());
        for (solo_region, paired_region) in
            solo.matched_regions.iter().zip(paired.matched_regions.iter())
        {
            assert_relative_eq!(
                solo_region.expected_shared_kmers,
                paired_region.expected_shared_kmers,
                epsilon = 1e-12
            );
            assert_eq!(solo_region.evalue, paired_region.evalue);
        }

        Ok(())
    }

    /// `max_evalue` keeps a pair at or below the cap. A pair with no region E-value is kept
    /// only by the uncapped default, so a finite cap never passes a pair it cannot judge.
    #[rstest]
    #[case(Some(9.99), 10.0, true)]
    #[case(Some(10.0), 10.0, true)] // at the cap: kept, the cap is inclusive
    #[case(Some(10.01), 10.0, false)]
    #[case(None, 10.0, false)]
    #[case(None, f64::INFINITY, true)]
    #[case(Some(1e300), f64::INFINITY, true)]
    fn test_evalue_passes_truth_table(
        #[case] best_evalue: Option<f64>,
        #[case] max_evalue: f64,
        #[case] expected: bool,
    ) {
        let filters = SearchFilters { max_evalue, ..SearchFilters::default() };
        assert_eq!(filters.evalue_passes(best_evalue), expected);
    }

    /// The Poisson survival function behind `--max-shared-kmer-pvalue`. The degenerate inputs return 1.0 (no evidence) instead of erroring or
    /// producing NaN, which a real search cannot reach but a caller can.
    #[test]
    fn test_poisson_survival_degenerate_inputs_yield_no_evidence() {
        assert_eq!(poisson_survival(0, 2.0), 1.0, "nothing observed is not surprising");
        assert_eq!(poisson_survival(5, 0.0), 1.0, "no null to be surprised against");
        assert_eq!(poisson_survival(5, -1.0), 1.0, "negative rate is not a distribution");
        assert_eq!(poisson_survival(5, f64::NAN), 1.0, "NaN rate is rejected by Poisson::new");
    }

    /// Observing what is expected is unsurprising; observing far more is not. Values are
    /// checked against the closed form of the survival function rather than restated constants.
    #[test]
    fn test_poisson_survival_matches_closed_form() {
        // P(X >= 1 | lambda) = 1 - e^-lambda
        assert_relative_eq!(poisson_survival(1, 0.5), 1.0 - (-0.5f64).exp(), epsilon = 1e-12);
        // P(X >= 2 | lambda) = 1 - e^-lambda(1 + lambda)
        assert_relative_eq!(poisson_survival(2, 0.5), 1.0 - (-0.5f64).exp() * 1.5, epsilon = 1e-12);
        // Strongly enriched observations get vanishing p-values, and p is monotonically
        // decreasing in the observed count for a fixed null.
        assert!(poisson_survival(20, 0.5) < poisson_survival(10, 0.5));
        assert!(poisson_survival(10, 0.5) < poisson_survival(2, 0.5));
        // Every value stays a probability.
        for observed in [1u32, 3, 10] {
            for lambda in [0.1f64, 1.0, 7.5] {
                let pvalue = poisson_survival(observed, lambda);
                assert!((0.0..=1.0).contains(&pvalue), "p={pvalue} out of range");
            }
        }
    }

    /// Enrichment reports 0.0 rather than +inf when there is no expectation to divide by, so
    /// downstream sorting and serialization never see an infinity.
    #[test]
    fn test_fold_enrichment_guards_zero_expectation() {
        assert_eq!(fold_enrichment(5, 0.0), 0.0);
        assert_eq!(fold_enrichment(0, 0.0), 0.0);
        assert_eq!(fold_enrichment(5, 2.0), 2.5);
        assert_eq!(fold_enrichment(0, 2.0), 0.0);
    }

    /// region_expectation only counts k-mers that fit entirely inside the region, which is what
    /// makes the shared-k-mer count exact at scaled=1. Checked against a hand-computed sum: with
    /// one signature in the database every k-mer has frequency 1/1, so lambda is just the number
    /// of query k-mer positions inside the window.
    #[test]
    fn test_region_expectation_counts_only_fully_contained_kmers() -> Result<()> {
        let ksize = 12;
        let temp_dir = TempDir::new()?;
        let index_path = temp_dir.path().join("index");
        let index = ProteomeIndex::new(&index_path, ksize, 1, "hp_lehninger2", true)?;
        index.process_fasta(TEST_CED9_FASTA, 0, DEFAULT_BATCH_SIZE)?;
        let searcher = ProteinSearcher::new(index)?;

        let (name, sequence) = read_first_fasta_record(TEST_CED9_FASTA)?;
        let sketch =
            ProteinSketch::from_protein_sequence(&name, &sequence, ksize, 1, "hp_lehninger2")?;
        let prefix = searcher.build_position_prefix(&sketch);

        // A window holding one k-mer: [0, 0 + 1) after the ksize adjustment.
        let single = region_expectation(&prefix, 0, ksize, ksize as usize);
        assert_relative_eq!(single, 1.0, epsilon = 1e-12);

        // Widening the region by one residue admits one more k-mer start.
        let double = region_expectation(&prefix, 0, ksize + 1, ksize as usize);
        assert_relative_eq!(double, 2.0, epsilon = 1e-12);

        // A span shorter than k contains no whole k-mer, so there is nothing to expect.
        let too_short = region_expectation(&prefix, 0, ksize - 1, ksize as usize);
        assert_eq!(too_short, 0.0);

        Ok(())
    }

    /// `prepare_query` copies each query k-mer's database frequency out of the k-mer-to-protein index files
    /// once, and `compare` reads only that copy. Worm Ced-9 against the first 25 BCL2-family
    /// proteins at hp_lehninger2 k=19, where only some of Ced-9's k-mers are in the database:
    /// the copy must hold exactly those, with the same counts, and nothing else.
    #[test]
    fn test_prepared_query_copies_every_database_frequency() -> Result<()> {
        let ksize = 19;
        let temp_dir = TempDir::new()?;
        let index =
            ProteomeIndex::new(temp_dir.path().join("index"), ksize, 1, "hp_lehninger2", true)?;
        index.process_fasta(TEST_FASTA_GZ, 0, DEFAULT_BATCH_SIZE)?;
        let searcher = ProteinSearcher::new(index)?;
        let (name, sequence) = read_first_fasta_record(TEST_CED9_FASTA)?;
        let sketch =
            ProteinSketch::from_protein_sequence(&name, &sequence, ksize, 1, "hp_lehninger2")?;
        let prepared = searcher.prepare_query(&sketch);

        let mins = sketch.signature().minhash.mins();
        let mut n_in_database = 0;
        for &hash in &mins {
            let expected = searcher.stats.kmer_frequency(hash);
            assert_eq!(prepared.kmer_frequency(hash), expected, "hash {hash}");
            assert_eq!(prepared.idf(hash), searcher.stats.idf(hash), "hash {hash}");
            n_in_database += usize::from(expected.is_some());
        }
        // 262 Ced-9 k-mers, 13 of them in the 25 proteins.
        assert_eq!((mins.len(), n_in_database, prepared.db_frequency.len()), (262, 13, 13));
        // A hash the query does not hold is not in the copy, even if the database has it.
        let kmer_protein_index = &searcher.stats.kmer_protein_index;
        let (other, _) = (0..kmer_protein_index.n_shards())
            .flat_map(|s| kmer_protein_index.shard(s))
            .find(|(h, _)| !mins.contains(h))
            .unwrap();
        assert_eq!(prepared.kmer_frequency(other), None);
        Ok(())
    }

    /// A k-mer window holding an ambiguous residue is sketched under every reading, so one
    /// query position carries several hashes. The prefix array must add those up: then the
    /// whole-query prefix total is the same sum `calculate_expected_shared_kmers` takes over
    /// every query hash, and a region covering the ambiguous
    /// residue counts both readings instead of whichever one HashMap iteration visited last.
    ///
    /// protein20 keeps Asp and Asn distinct, so the B really does yield two different hashes
    /// per window covering it.
    #[test]
    fn test_prefix_sums_add_every_reading_of_an_ambiguous_residue() -> Result<()> {
        let ksize = 5;
        let temp_dir = TempDir::new()?;
        let index_path = temp_dir.path().join("index");
        let index = ProteomeIndex::new(&index_path, ksize, 1, "protein20", true)?;
        index.process_fasta(TEST_FASTA_GZ, 0, DEFAULT_BATCH_SIZE)?;
        let searcher = ProteinSearcher::new(index)?;

        // BCL2_HUMAN (P10415) residues 1-32 with the Asp at index 9 written as B (Asp or Asn).
        let with_b = "MAHAGRTGYBNREIVMKYIHYKLSQRGYEWDA";
        let sketch = ProteinSketch::from_protein_sequence("bcl2_b", with_b, ksize, 1, "protein20")?;
        let prepared = searcher.prepare_query(&sketch);

        // 28 windows, plus one extra hash for each of the 5 windows covering the B.
        assert_eq!(sketch.mins_as_set().len(), 33);
        assert_eq!(prepared.position_prefix.len(), 29);

        // Whole-query totals agree with the per-hash sums for a target of mean size.
        let n = searcher.stats.total_signatures as f64;
        let shares = sketch
            .signature()
            .minhash
            .mins()
            .into_iter()
            .map(|h| searcher.stats.kmer_frequency(h).unwrap_or(1) as f64 / n);
        let expected_total = expected_shared_kmers(shares, 1.0);
        let total_prefix = *prepared.position_prefix.last().unwrap();
        assert_relative_eq!(total_prefix, expected_total, epsilon = 1e-12);

        // The window [5, 14) holds k-mer starts 5..=9, all covering the B. The Asp readings
        // are BCL2's own k-mers; the Asn readings are in no target, so they count as
        // frequency 1 for lambda.
        let k = ksize as usize;
        let lambda = region_expectation(&prepared.position_prefix, 5, 14, k);
        // 10 hashes at frequency 1 out of 25 targets.
        assert_relative_eq!(lambda, 10.0 / 25.0, epsilon = 1e-12);
        assert_relative_eq!(expected_total, 1.4, epsilon = 1e-12);
        assert_relative_eq!(prepared.tfidf, 88.74222873518976, epsilon = 1e-12);

        Ok(())
    }

    /// The chance-shared count follows 1 - (1 - f)^r: at the mean size (r = 1) it is the plain
    /// sum of shares, at twice the mean a k-mer in half the proteins is shared with
    /// probability 3/4, a k-mer in every protein stays at 1 however large the target, and a
    /// k-mer too rare for 1 - f to differ from 1 in f64 still counts.
    #[test]
    fn test_expected_shared_kmers_scales_with_target_size() {
        let shares = [0.5, 0.1, 1.0];
        assert_relative_eq!(expected_shared_kmers(shares.into_iter(), 1.0), 1.6, epsilon = 1e-12);
        assert_relative_eq!(
            expected_shared_kmers(shares.into_iter(), 2.0),
            0.75 + 0.19 + 1.0,
            epsilon = 1e-12
        );
        assert_relative_eq!(expected_shared_kmers([1.0].into_iter(), 60.0), 1.0, epsilon = 1e-12);
        assert_relative_eq!(
            expected_shared_kmers([1e-18].into_iter(), 50.0),
            5e-17,
            max_relative = 1e-9
        );
    }

    /// A target with no k-mers shares none by chance. Without the guard, a k-mer in every
    /// protein (here the single protein of a one-protein database, f = 1/1) gives
    /// 0 * ln(0) = NaN.
    #[test]
    fn test_empty_target_expects_no_shared_kmers() -> Result<()> {
        let ksize = 5;
        let temp_dir = TempDir::new()?;
        let index = ProteomeIndex::new(temp_dir.path().join("index"), ksize, 1, "protein20", true)?;
        let sig = index.create_protein_signature(BCL2_1_32, "bcl2")?;
        index.store_signatures(vec![sig])?;
        let searcher = ProteinSearcher::new(index)?;
        assert_eq!(searcher.stats.total_signatures, 1);
        let sketch =
            ProteinSketch::from_protein_sequence("bcl2", BCL2_1_32, ksize, 1, "protein20")?;
        assert_eq!(searcher.calculate_expected_shared_kmers(&sketch, 0), 0.0);
        Ok(())
    }

    /// On a real index, a larger target is expected to share more k-mers with the same query,
    /// so the same observed count is less surprising against it.
    ///
    /// The fixture holds 25 proteins and 9_167 (protein, k-mer) pairs at protein20 k=5, so the
    /// mean protein has 9_167 / 25 = 366.68 k-mers. Targets of 91 and 1_466 k-mers have
    /// r = 0.248 and r = 3.998. The query's 28 k-mers are held 30 times across the 25
    /// proteins, so the shares f(h) sum to 30 / 25 = 1.2, the count at r = 1. The small
    /// target's count, 0.303, is close to 0.248 * 1.2 = 0.298, as it should be when most f(h)
    /// are small. The large target's, 4.482, is below 3.998 * 1.2 = 4.798 because the common
    /// k-mers' terms are capped below 1. The exact values below are what the code returns;
    /// the arithmetic above is the check on them.
    #[test]
    fn test_larger_target_expects_more_shared_kmers() -> Result<()> {
        let ksize = 5;
        let temp_dir = TempDir::new()?;
        let index = ProteomeIndex::new(temp_dir.path().join("index"), ksize, 1, "protein20", true)?;
        index.process_fasta(TEST_FASTA_GZ, 0, DEFAULT_BATCH_SIZE)?;
        let searcher = ProteinSearcher::new(index)?;
        let sketch =
            ProteinSketch::from_protein_sequence("bcl2", BCL2_1_32, ksize, 1, "protein20")?;
        assert_eq!(searcher.stats.total_signatures, 25);
        assert_eq!(searcher.db_n_kmers, 9_167);
        assert_eq!(sketch.signature().minhash.mins().len(), BCL2_1_32_KMERS_K5);
        // How many fixture proteins hold each query k-mer, summed: the count at r = 1 is this
        // over 25, computed here without the formula under test.
        let proteins_holding: usize = sketch
            .signature()
            .minhash
            .mins()
            .into_iter()
            .map(|h| searcher.stats.kmer_frequency(h).unwrap_or(1))
            .sum();
        assert_eq!(proteins_holding, 30);
        let small = searcher.calculate_expected_shared_kmers(&sketch, 91);
        let large = searcher.calculate_expected_shared_kmers(&sketch, 1_466);
        assert_relative_eq!(small, 0.303_034_684_314_427_2, epsilon = 1e-12);
        assert_relative_eq!(large, 4.482_198_746_795_942, epsilon = 1e-12);
        // Three shared k-mers: p = 0.0037 against the small target, 0.82 against the large one.
        assert_relative_eq!(
            poisson_survival(3, small),
            3.701_531_296_595_339_5e-3,
            epsilon = 1e-15
        );
        assert_relative_eq!(poisson_survival(3, large), 0.824_409_746_294_393_1, epsilon = 1e-12);
        Ok(())
    }

    /// With no proteins indexed there is no mean protein size to scale by (0 / 0), so the
    /// expected count is 0.0 rather than NaN, and the p-value reads it as no evidence.
    #[test]
    fn test_empty_database_expects_no_shared_kmers() -> Result<()> {
        let ksize = 5;
        let temp_dir = TempDir::new()?;
        let index = ProteomeIndex::new(temp_dir.path().join("index"), ksize, 1, "protein20", true)?;
        let searcher = ProteinSearcher::new(index)?;
        assert_eq!(searcher.stats.total_signatures, 0);
        assert_eq!(searcher.db_n_kmers, 0);
        let sketch =
            ProteinSketch::from_protein_sequence("bcl2", BCL2_1_32, ksize, 1, "protein20")?;
        let expected = searcher.calculate_expected_shared_kmers(&sketch, BCL2_1_32_KMERS_K5);
        assert_eq!(expected, 0.0);
        assert_eq!(poisson_survival(3, expected), 1.0);
        Ok(())
    }

    /// A region whose expectation is zero must not produce NaN or infinity downstream. This is
    /// the pairing the guards in poisson_survival/fold_enrichment exist for.
    #[test]
    fn test_zero_expectation_region_stays_finite() {
        let pvalue = poisson_survival(5, 0.0);
        let enrichment = fold_enrichment(5, 0.0);
        assert_eq!(pvalue, 1.0);
        assert_eq!(enrichment, 0.0);
        assert!(pvalue.is_finite() && enrichment.is_finite());
    }

    /// all-vs-all searches the database against itself. It had no test at all, and it is one of
    /// the three entry points that has to supply its own query count, so it is the place a
    /// wrong `total_queries` would go unnoticed.
    #[test]
    fn test_search_all_vs_all_skips_self_and_counts_its_own_queries() -> Result<()> {
        let ksize = 12;
        let temp_dir = TempDir::new()?;
        let index_path = temp_dir.path().join("index");
        let index = ProteomeIndex::new(&index_path, ksize, 1, "hp_lehninger2", true)?;
        index.process_fasta(TEST_FASTA_GZ, 0, DEFAULT_BATCH_SIZE)?;
        assert_eq!(index.signature_count(), 25);

        let searcher = ProteinSearcher::new(index)?;
        let results = searcher.search_all_vs_all(&SearchFilters::default())?;
        assert!(!results.is_empty(), "a family database should match itself across members");

        for result in &results {
            // compare() drops self-matches by md5, so no protein may match itself.
            assert_ne!(
                result.query_md5, result.target_md5,
                "self-match leaked into all-vs-all: {}",
                result.query_name
            );
            // Every query is also a target here, so the run count is the database size.
            assert_eq!(result.run_n_queries, 25);
            assert_eq!(result.db_n_targets, 25);
        }

        // Sorted by containment descending, same contract as search().
        for pair in results.windows(2) {
            assert!(pair[0].containment >= pair[1].containment, "results must stay sorted");
        }

        Ok(())
    }
}

#[cfg(test)]
mod ka_calibration_tests {
    use super::*;
    use crate::evalue::ScoreBins;
    use crate::tests::test_fixtures::{TEST_BLC2_FASTA, TEST_FASTA_GZ};
    use approx::assert_relative_eq;
    use needletail::parse_fastx_file;
    use tempfile::TempDir;

    fn shuffled_settings(mismatch_penalty: f64, n_queries: usize) -> KaCalibrationSettings {
        KaCalibrationSettings {
            scoring: ExtensionScoring { mismatch_penalty, xdrop: DEFAULT_XDROP },
            null: DecoyNull::Shuffled,
            reference: DecoyNull::Shuffled,
            reference_shuffles: 1,
            n_queries,
            seed: 1,
            area: KaArea::Residues,
        }
    }

    fn searcher_on_first25() -> Result<(TempDir, ProteinSearcher)> {
        let temp_dir = TempDir::new()?;
        let index_path = temp_dir.path().join("index");
        let index = ProteomeIndex::new(&index_path, 12, 1, "hp_lehninger2", true)?;
        index.process_fasta(TEST_FASTA_GZ, 0, 1000)?;
        // The fits below are worked out with lambda from the whole proteins. Stored as the
        // index's rule, so a fit stored here is one the searcher may read back.
        index.put_pr_same_rule(PrSameScope::Pair)?;
        let searcher = ProteinSearcher::new(index)?;
        assert_eq!(searcher.pr_same_scope(), PrSameScope::Pair);
        Ok((temp_dir, searcher))
    }

    /// Mismatch penalty for the `calibration_bins` tests, the one the fit tests below use.
    const BINS_TEST_MISMATCH_PENALTY: f64 = 2.0;
    /// Queries drawn for the `calibration_bins` tests: all 25 proteins of the fixture.
    const BINS_TEST_N_QUERIES: usize = 25;
    /// The comparison below is exact, so this only guards against comparing two empty
    /// bins. 25 shuffled queries at penalty 2 give 9,576 regions in the fit test below.
    const BINS_TEST_MIN_REGIONS: u64 = 1000;

    /// `calibration_bins` counts regions as each target is compared. It must give the bins
    /// that searching each query with `search_one`, dropping the query's own database
    /// entry and binning every region's score, gives. With `repeats` decoys made from each
    /// target, several queries share one `source_md5`, as in the fit's reference curve.
    fn check_calibration_bins_match_search_one(repeats: usize) -> Result<()> {
        let (_dir, mut searcher) = searcher_on_first25()?;
        searcher.extension = Some(ExtensionParams {
            scoring: ExtensionScoring {
                mismatch_penalty: BINS_TEST_MISMATCH_PENALTY,
                xdrop: DEFAULT_XDROP,
            },
            ka: Some(KaParams { k: 1.0, r_database: 1.0 }),
            chain_max_gap: 0,
            chain_max_shift: 0,
        });
        let (queries, _) =
            searcher.calibration_queries(DecoyNull::Shuffled, BINS_TEST_N_QUERIES, repeats, 1)?;
        assert_eq!(queries.len(), BINS_TEST_N_QUERIES * repeats);
        let filters = ProteinSearcher::calibration_filters();
        let mut scores = Vec::new();
        for (source_md5, query) in &queries {
            for result in searcher.search_one(query, &filters, queries.len()) {
                if &result.target_md5 != source_md5 {
                    // Written out again on purpose: an independent check of the bin
                    // formula in `calibration_bins`, not a call to shared code.
                    scores.extend(
                        result
                            .matched_regions
                            .iter()
                            .map(|r| r.ka_bits * std::f64::consts::LN_2 / BIN_WIDTH),
                    );
                }
            }
        }
        let bins = searcher.calibration_bins(&queries).counts;
        assert!(bins.n_regions() > BINS_TEST_MIN_REGIONS, "{}", bins.n_regions());
        assert_eq!(bins, scores.into_iter().collect::<ScoreBins>());
        Ok(())
    }

    #[test]
    fn test_calibration_bins_match_search_one_scores() -> Result<()> {
        check_calibration_bins_match_search_one(1)
    }

    #[test]
    fn test_calibration_bins_match_search_one_scores_with_repeated_decoys() -> Result<()> {
        check_calibration_bins_match_search_one(2)
    }

    /// An index built without raw sequences has nothing to make calibration queries from,
    /// and nothing to extend either, so asking for a fit stops the search with the reason.
    #[test]
    fn test_resolve_ka_refuses_an_index_without_raw_sequences() -> Result<()> {
        let temp_dir = TempDir::new()?;
        let index =
            ProteomeIndex::new(temp_dir.path().join("index"), 12, 1, "hp_lehninger2", false)?;
        index.process_fasta(TEST_FASTA_GZ, 0, 1000)?;
        let mut searcher = ProteinSearcher::new(index)?;
        let err = searcher.resolve_ka(None, shuffled_settings(2.0, 25)).unwrap_err();
        println!("{err}");
        assert_eq!(
            err.to_string(),
            "Anyhow error: no Karlin-Altschul fit for mismatch penalty 2, give-up margin 8: the \
             index stores \
             no raw sequences to build calibration queries from, so no fit can be made on it. \
             Pass --ka-k."
        );
        Ok(())
    }

    /// The fit is reproducible from the seed, is stored under its scoring and found again
    /// by `resolve_ka`, which otherwise runs it when asked and refuses when not allowed
    /// to, and `--ka-k` wins over it.
    #[test]
    fn test_calibrate_ka_on_first25_is_stored_and_reused() -> Result<()> {
        let (_dir, mut searcher) = searcher_on_first25()?;
        let report = searcher.calibrate_ka(shuffled_settings(2.0, 25))?;
        let fit =
            report.fitted.clone().expect("25 shuffled BCL2 queries give thousands of regions");
        assert_eq!(searcher.extension, None, "calibration restores the extension setting");
        // 25 shuffled queries against the 25 BCL2-family proteins at hp k=12, penalty 2:
        // 9,288 query residues against the database's 9,288 residues, no homolog excess, the line
        // read off the top 8 bins of x = lambda S (half a nat each) with at least 30
        // regions, x 7.5 to 11.5 nats.
        assert_eq!((fit.n_queries, fit.n_regions), (25, 9576));
        assert_eq!((fit.query_residues, fit.database_residues), (9288, 9288));
        assert_eq!((fit.score_lo, fit.score_hi, fit.bend_score), (15, 22, None));
        assert_eq!(fit.x_range(), (7.5, 11.5));
        assert!((fit.r_database - 0.846_869_675_267_072).abs() < 1e-12, "{}", fit.r_database);
        // The same line as when N was the 8,340 database k-mers, divided by 9,288 instead.
        assert!((fit.k - 0.015_285_759_225_763_968 * 8340.0 / 9288.0).abs() < 1e-12, "{}", fit.k);
        assert!((fit.rms_residual - 0.084_113_149_881_278_44).abs() < 1e-12);
        // The BCL2 family is half hydrophobic in the Lehninger classes, so a = 0.5 and the
        // closed-form lambda is ln of the golden ratio.
        assert!((fit.match_probability - 0.500_001_136_008_712_7).abs() < 1e-12);
        assert!((fit.lambda_analytic - 0.481_208_536_966_019_95).abs() < 1e-12);
        assert_eq!(fit.survival[0].1, 9576);

        // Same seed, same fit.
        let again = searcher.calibrate_ka(shuffled_settings(2.0, 25))?;
        assert_eq!(again, report);

        let (params, source) = searcher.resolve_ka(None, shuffled_settings(2.0, 25))?;
        assert_eq!(params, Some(fit.ka_params()));
        assert_eq!(source, KaSource::Fitted(Box::new(fit.clone())));

        searcher.index().put_ka_calibration(&fit, None)?;
        let (params, source) = searcher.resolve_ka(None, shuffled_settings(2.0, 0))?;
        assert_eq!(params, Some(fit.ka_params()));
        assert_eq!(source, KaSource::Index(Box::new(fit.clone())));

        let given = KaParams { k: 0.03, r_database: 1.0 };
        let (params, source) = searcher.resolve_ka(Some(given), shuffled_settings(2.0, 0))?;
        assert_eq!((params, source), (Some(given), KaSource::Given));

        // A whole fit given by hand wins over the stored one and is used as given.
        let other = KaParams { k: 0.0115, r_database: 0.806 };
        let (params, source) = searcher.resolve_ka(Some(other), shuffled_settings(2.0, 0))?;
        assert_eq!((params, source), (Some(other), KaSource::GivenFit));

        // No stored fit for penalty 3, no queries allowed and no K given: no K, not a
        // guessed one, and the reason is kept.
        let (params, source) = searcher.resolve_ka(None, shuffled_settings(3.0, 0))?;
        assert_eq!(params, None);
        let KaSource::Unfitted(reason) = source else { panic!("{source}") };
        assert!(
            reason.contains(
                "the index has none for mismatch penalty 3, give-up margin 8, and \
                 --ka-queries 0 forbids fitting one now"
            ),
            "{reason}"
        );
        Ok(())
    }

    /// Shuffling each reference query several times multiplies the chance curve and
    /// leaves the real one alone, which is what lets a starved fit reach the 30 regions a
    /// score bin needs. Under the database null with 25 queries: four shuffles give four
    /// times the reference queries and about four times the chance regions, while the
    /// real side is identical to the one shuffle run.
    #[test]
    fn test_reference_shuffles_multiply_only_the_chance_curve() -> Result<()> {
        let (_dir, mut searcher) = searcher_on_first25()?;
        let settings = |shuffles| KaCalibrationSettings {
            scoring: ExtensionScoring { mismatch_penalty: 2.0, xdrop: DEFAULT_XDROP },
            null: DecoyNull::Database,
            reference: DecoyNull::ShuffledDipeptide,
            reference_shuffles: shuffles,
            n_queries: 25,
            seed: 1,
            area: KaArea::Residues,
        };
        let one = searcher.calibrate_ka(settings(1))?;
        let four = searcher.calibrate_ka(settings(4))?;
        println!("{one:?}\n{four:?}");
        let survival = |r: &KaCalibrationReport| r.fitted.as_ref().unwrap().survival.clone();
        assert_eq!((one.n_queries, four.n_queries), (25, 25), "the real side is untouched");
        assert_eq!((one.n_regions, four.n_regions), (9838, 9838));
        assert_eq!(survival(&one), survival(&four));
        assert_eq!((one.n_reference_queries, four.n_reference_queries), (25, 100));
        // 37_750 / 9_377 = 4.0: four shuffles, four times the chance regions.
        assert_eq!((one.n_reference_regions, four.n_reference_regions), (9377, 37750));
        // The fit itself moves: more chance regions shrink each bin's noise allowance, so the
        // stop where the real curve rises above the chance curve fires at a different bin.
        let fit = |r: &KaCalibrationReport| {
            let f = r.fitted.as_ref().unwrap();
            (f.r_database, f.k)
        };
        let ((r1, k1), (r4, k4)) = (fit(&one), fit(&four));
        assert_relative_eq!(r1, 0.8055981514319699, epsilon = 1e-12);
        // K is the fitted height over N = 9,288 database residues; it was over 8,340 k-mers.
        let per_residue = 8340.0 / 9288.0;
        assert_relative_eq!(k1, 0.011522349930672795 * per_residue, epsilon = 1e-12);
        assert_relative_eq!(r4, 0.8464263063538485, epsilon = 1e-12);
        assert_relative_eq!(k4, 0.015400688613533853 * per_residue, epsilon = 1e-12);
        Ok(())
    }

    /// A `score-length` fit of the 25 BCL2-family proteins, ready to score regions.
    fn searcher_with_score_length_fit() -> Result<(TempDir, ProteinSearcher, KaParams)> {
        let (dir, mut searcher) = searcher_on_first25()?;
        let settings =
            KaCalibrationSettings { area: KaArea::ScoreLength, ..shuffled_settings(2.0, 25) };
        let (ka, source) = searcher.resolve_ka(None, settings)?;
        assert_eq!(
            searcher.search_area_line(&source)?.as_deref(),
            Some(
                "Search area: score-length (the places where a chance region of the same score \
                 fits)"
            )
        );
        Ok((dir, searcher, ka.expect("25 queries fill the bins")))
    }

    /// `score-length` reads the same bins as `residues`: the region counts, the window and the
    /// curve do not change, only K, r_database and the residual do. Longer chance regions fit
    /// in fewer places, so part of the fall in the counts comes from the places, and
    /// r_database, the part left to the score, goes down from 0.847. Both numbers are worked out
    /// again below from the counts and places of the eight bins: the textbook least-squares
    /// slope and height of ln(count / places), then r_database = -slope / 0.5 and
    /// K = e^height / (1 - e^slope).
    #[test]
    fn score_length_fit_reads_the_same_bins() -> Result<()> {
        let (_dir, mut searcher) = searcher_on_first25()?;
        let residues = searcher.calibrate_ka(shuffled_settings(2.0, 25))?;
        let settings =
            KaCalibrationSettings { area: KaArea::ScoreLength, ..shuffled_settings(2.0, 25) };
        let by_length = searcher.calibrate_ka(settings)?;
        assert_eq!(residues.score_length, None);
        let (old, new) = (residues.fitted.unwrap(), by_length.fitted.unwrap());
        assert_eq!((new.score_lo, new.score_hi, &new.survival), (15, 22, &old.survival));
        assert_relative_eq!(new.r_database, 0.819_129_446_544_823_6, epsilon = 1e-12);
        assert_relative_eq!(new.k, 0.012_920_660_019_701_6, epsilon = 1e-12);
        let at_least = |bin: i64| new.survival.iter().find(|s| s.0 == bin).map_or(0, |s| s.1);
        let places = by_length.score_length.unwrap().places;
        let places_in = |bin: i64| places.iter().find(|p| p.0 == bin).unwrap().1;
        let y: Vec<f64> = (15..=22)
            .map(|b| ((at_least(b) - at_least(b + 1)) as f64 / places_in(b)).ln())
            .collect();
        // The bins are 15 to 22: their mean is 18.5 and their squared distances from it sum to 42.
        let slope = (0..8).map(|i| (i as f64 - 3.5) * y[i]).sum::<f64>() / 42.0;
        let height = y.iter().sum::<f64>() / 8.0 - slope * 18.5;
        assert_relative_eq!(new.r_database, -slope / 0.5, epsilon = 1e-9);
        assert_relative_eq!(new.k, height.exp() / (1.0 - slope.exp()), epsilon = 1e-9);
        let expected = KaCalibration {
            k: new.k,
            r_database: new.r_database,
            rms_residual: new.rms_residual,
            ..old
        };
        assert_eq!(new, expected);
        Ok(())
    }

    /// When no `score-length` fit can be made, the `residues` one is kept whole, no table goes
    /// with it, and the search log says which count is used. Here the sequence lengths are
    /// missing and the index holds no fit that could name the command to count them.
    #[test]
    fn score_length_falls_back_to_the_residues_fit() -> Result<()> {
        let (_dir, mut searcher) = searcher_on_first25()?;
        let residues = searcher.calibrate_ka(shuffled_settings(2.0, 25))?;
        searcher.length_counts = None;
        let settings =
            KaCalibrationSettings { area: KaArea::ScoreLength, ..shuffled_settings(2.0, 25) };
        assert_eq!(searcher.calibrate_ka(settings)?, residues);
        let (ka, source) = searcher.resolve_ka(None, settings)?;
        assert_eq!(ka, residues.fitted.map(|fit| fit.ka_params()));
        assert_eq!(searcher.ell_table, None);
        assert_eq!(
            searcher.search_area_line(&source)?.as_deref(),
            Some(
                "Search area: residues (the index counts score-length places, but the fit made \
                 now could not)"
            )
        );
        Ok(())
    }

    /// Sequence lengths that cannot be decoded do not keep the index from opening, and
    /// counting them again brings back the ones that were saved.
    #[test]
    fn unreadable_lengths_are_counted_again() -> Result<()> {
        let (dir, searcher) = searcher_on_first25()?;
        let saved = searcher.length_counts.clone();
        searcher.index().cut_length_counts()?;
        drop(searcher);
        let index = ProteomeIndex::open_for_calibration(dir.path().join("index"))?;
        let mut searcher = ProteinSearcher::new(index)?;
        assert_eq!(searcher.length_counts, None);
        searcher.ensure_sequence_lengths()?;
        assert_eq!(searcher.length_counts, saved);
        assert!(saved.is_some());
        Ok(())
    }

    #[test]
    fn paths_are_quoted_for_the_shell_when_needed() {
        assert_eq!(shell_quoted("/data/bcl2.k12.rocksdb"), "/data/bcl2.k12.rocksdb");
        assert_eq!(shell_quoted("/data/my index"), "'/data/my index'");
        assert_eq!(shell_quoted("Ced's"), r"'Ced'\''s'");
    }

    /// The E-value depends on a region's score, not on its length: 18 matches and 2 mismatches
    /// over 20 positions, and 138 and 62 over 200, both score 14 and get one E-value.
    ///
    /// The same score in the first 51 of BCL-2's 239 residues, a query as short as the random
    /// one in `evalue::tests::query_shorter_than_the_mean_region_keeps_the_database`. Chance
    /// regions that score 14 are shorter than that, those that score 40 longer. At 40 the query
    /// counts one place and the database keeps all the places it has at that length.
    ///
    /// `docs/images/ka_area_bcl2_places.png` draws the lengths and places of this index, with
    /// one floor under the query's places and one under the database's, from
    /// `docs/ka_area/bcl2_places.csv`, which this test checks row by row.
    #[test]
    fn same_x_same_evalue() -> Result<()> {
        let (_dir, searcher, ka) = searcher_with_score_length_fit()?;
        let mut reader = parse_fastx_file(TEST_BLC2_FASTA)?;
        let record = reader.next().expect("one record")?;
        let sequence = String::from_utf8(record.seq().to_vec())?;
        let sketch =
            |seq: &str| ProteinSketch::from_protein_sequence("BCL2", seq, 12, 1, "hp_lehninger2");
        let (whole, short) = (sketch(&sequence)?, sketch(&sequence[..51])?);
        let hits = searcher.search(std::slice::from_ref(&whole), &SearchFilters::default())?;
        let region = |length: u32, n_mismatches: u32| {
            let pr_same = Some(0.5);
            MatchedRegion { length, n_mismatches, pr_same, ..hits[0].matched_regions[0].clone() }
        };
        let evalues = |query: &ProteinSketch| {
            let mut regions = [region(20, 2), region(200, 62), region(40, 0)];
            let scoring = ExtensionScoring { mismatch_penalty: 2.0, xdrop: DEFAULT_XDROP };
            searcher.score_extended(&mut regions, &searcher.prepare_query(query), scoring, ka);
            regions.map(|r| r.ka_evalue.unwrap())
        };
        // ln of the golden ratio is lambda at pr_same 0.5 and penalty 2.
        let lambda = ((1.0 + 5f64.sqrt()) / 2.0).ln();
        let ell = |score: f64| searcher.ell_table.as_ref().unwrap().ell(score_bin(lambda * score));
        let lengths = searcher.length_counts.as_ref().unwrap();
        let by_hand = |query_places: f64, score: f64| {
            let starts = |n: u32| (f64::from(n) - ell(score) + 1.0).max(0.0);
            let database: f64 = lengths.iter().map(|&(n, c)| c as f64 * starts(n)).sum();
            assert!(database > 1.0, "{database}");
            ka.k * query_places * database * (-ka.r_database * lambda * score).exp()
        };

        assert!(ell(14.0) < 51.0 && 51.0 < ell(40.0), "{} {}", ell(14.0), ell(40.0));
        let whole = evalues(&whole);
        assert_eq!(whole[0], whole[1]);
        assert_relative_eq!(whole[0], by_hand(240.0 - ell(14.0), 14.0), max_relative = 1e-9);
        assert_relative_eq!(whole[2], by_hand(240.0 - ell(40.0), 40.0), max_relative = 1e-9);
        let short = evalues(&short);
        assert_relative_eq!(short[0], by_hand(52.0 - ell(14.0), 14.0), max_relative = 1e-9);
        assert_relative_eq!(short[2], by_hand(1.0, 40.0), max_relative = 1e-9);

        let drawn = include_str!("../../docs/ka_area/bcl2_places.csv");
        assert_eq!(drawn.lines().skip(1).count(), 45);
        for row in drawn.lines().skip(1) {
            let fields: Vec<&str> = row.split(',').collect();
            let number = |i: usize| fields[i].parse::<f64>().unwrap();
            let ell = searcher.ell_table.as_ref().unwrap().ell(score_bin(number(0)));
            assert_relative_eq!(number(1), ell, max_relative = 1e-9);
            assert_relative_eq!(number(3), query_places(239.0, ell), max_relative = 1e-9);
            assert_relative_eq!(number(4), query_places(51.0, ell), max_relative = 1e-9);
            assert_relative_eq!(number(5), database_places(lengths, ell), max_relative = 1e-9);
        }
        Ok(())
    }

    /// Places are kept per query for the score bins below `CACHED_PLACES_BINS` (256 nats) and
    /// counted each time above them. With one mean length for every score, 36, both ways give
    /// the places at 36 residues. A calibration in between leaves the table as it was.
    #[test]
    fn places_above_the_kept_bins_and_after_a_calibration() -> Result<()> {
        let (_dir, mut searcher, _) = searcher_with_score_length_fit()?;
        let before = searcher.ell_table.clone();
        assert!(before.is_some());
        searcher.calibrate_ka(shuffled_settings(2.0, 25))?;
        assert_eq!(searcher.ell_table, before);

        let mut bins = RegionBins::default();
        (0..30).for_each(|_| bins.add(20.5, 36));
        let flat = EllTable::new(&bins, 20, 20).unwrap();
        let mut reader = parse_fastx_file(TEST_BLC2_FASTA)?;
        let record = reader.next().expect("one record")?;
        let sequence = String::from_utf8(record.seq().to_vec())?;
        let query =
            ProteinSketch::from_protein_sequence("BCL2", &sequence, 12, 1, "hp_lehninger2")?;
        let prepared = searcher.prepare_query(&query);
        let lengths = searcher.length_counts.as_ref().unwrap();
        let starts = |n: f64| (n - 35.0).max(0.0);
        let database: f64 = lengths.iter().map(|&(n, c)| c as f64 * starts(f64::from(n))).sum();
        let by_hand = starts(239.0) * database;
        assert!(database > 1.0 && by_hand > database, "{by_hand}");
        for x in [10.0, 255.9, 256.0, 300.0] {
            assert_eq!(searcher.places(&prepared, &flat, x), by_hand, "x = {x}");
        }
        Ok(())
    }

    /// A protein20 index of the 25 BCL2-family proteins at k = `ksize`, scaled 1.
    fn searcher_on_first25_protein20(ksize: u32) -> Result<(TempDir, ProteinSearcher)> {
        let temp_dir = TempDir::new()?;
        let index = ProteomeIndex::new(temp_dir.path().join("index"), ksize, 1, "protein20", true)?;
        index.process_fasta(TEST_FASTA_GZ, 0, 1000)?;
        // The protein20 numbers pinned with this searcher were measured with Pr(same) from
        // each region, so the index stores that rule and the searcher starts on it.
        index.put_pr_same_rule(PrSameScope::Region)?;
        Ok((temp_dir, ProteinSearcher::new(index)?))
    }

    /// Notebook 342's protein20 scoring: mismatch penalty 0.14, give-up margin 0.57.
    fn nb342_protein20_settings() -> KaCalibrationSettings {
        let mut settings = shuffled_settings(0.14, 25);
        settings.scoring.xdrop = 0.57;
        settings
    }

    /// Sum of squared residue frequencies over every sequence in `fasta`, counted here
    /// straight from the file rather than through a sketch.
    fn residue_match_probability(fasta: &str) -> Result<f64> {
        let mut counts = [0u64; 256];
        let mut reader = parse_fastx_file(fasta)?;
        while let Some(record) = reader.next() {
            for &b in record?.seq().iter() {
                counts[b as usize] += 1;
            }
        }
        let total = counts.iter().sum::<u64>() as f64;
        Ok(counts.iter().map(|&c| (c as f64 / total).powi(2)).sum())
    }

    /// protein20 stores no encoded sequence (its classes are the residues themselves), so
    /// the database's match probability has to be counted on the raw residues. Read off
    /// the encoded sequence alone it came out 0 and the closed form had no K, as in
    /// notebook 342 (2024-kmerseek-analysis PR 152).
    #[test]
    fn test_calibration_match_probability_protein20_counts_residues() -> Result<()> {
        let (_dir, searcher) = searcher_on_first25_protein20(5)?;
        let (queries, match_probability) =
            searcher.calibration_queries(DecoyNull::Shuffled, 25, 1, 1)?;
        assert_eq!(queries.len(), 25);
        // All 25 targets are sampled (COMPOSITION_SAMPLE is 200), so this is the whole
        // fixture's composition: 9,288 residues, sum of p^2 over the 20 amino acids.
        let by_hand = residue_match_probability(TEST_FASTA_GZ)?;
        assert_relative_eq!(match_probability, by_hand, epsilon = 1e-15);
        assert_relative_eq!(match_probability, 0.060_755_021_065_774_63, epsilon = 1e-15);
        // The closed-form lambda at penalty 0.14 is positive now. The closed-form K stays
        // None at 0.14 for its own reason: it needs a whole-number penalty.
        let lambda = karlin_altschul_lambda(match_probability, 0.14);
        assert_relative_eq!(lambda, 1.244_939_013_824_447_8, epsilon = 1e-12);
        assert_eq!(crate::evalue::karlin_altschul_k_theory(match_probability, 0.14), None);
        let k_at_1 = crate::evalue::karlin_altschul_k_theory(match_probability, 1.0).unwrap();
        assert_relative_eq!(k_at_1, 0.821_664_872_727_264_6, epsilon = 1e-12);
        Ok(())
    }

    /// Calibration bins every region by its `ka_bits`, which were only set when both
    /// sequences had an encoded copy. For protein20 every region landed in bin 0, and the
    /// fit was refused for "fewer than 4 score bins" however many queries ran.
    ///
    /// `scripts/plot_protein20_calibration.py` draws these bins as
    /// `docs/images/protein20_calibration_bcl2_first25_k5.*`. Update both if they change.
    #[test]
    fn test_calibration_bins_protein20_spread_past_zero() -> Result<()> {
        let (_dir, mut searcher) = searcher_on_first25_protein20(5)?;
        let settings = nb342_protein20_settings();
        let (queries, _) = searcher.calibration_queries(settings.null, 25, 1, settings.seed)?;
        searcher.extension = Some(ExtensionParams {
            scoring: settings.scoring,
            ka: Some(KaParams { k: 1.0, r_database: 1.0 }),
            chain_max_gap: 0,
            chain_max_shift: 0,
        });
        let bins = searcher.calibration_bins(&queries).counts;
        // 64 regions from 25 shuffled queries at k = 5, in half-nat bins 6 to 18. Extension
        // walks the raw residues for protein20, so some regions score above their exact run.
        let expected: ScoreBins = [
            (6, 1),
            (7, 1),
            (8, 4),
            (9, 7),
            (10, 9),
            (11, 5),
            (12, 13),
            (13, 11),
            (14, 4),
            (15, 1),
            (16, 2),
            (17, 5),
            (18, 1),
        ]
        .into_iter()
        .flat_map(|(bin, n)| std::iter::repeat_n(bin as f64 + 0.5, n))
        .collect();
        assert_eq!(bins, expected);
        Ok(())
    }

    /// At k = 3 the 25 proteins give enough chance regions for a protein20 fit. At k = 5
    /// they give 64, too few, and the refusal says so; on a whole proteome (notebook 342's
    /// 239 million regions) k = 5 has plenty.
    #[test]
    fn test_calibrate_ka_on_protein20() -> Result<()> {
        let (_dir, mut searcher) = searcher_on_first25_protein20(3)?;
        let report = searcher.calibrate_ka(nb342_protein20_settings())?;
        let fit = report.fitted.expect("17,050 regions at k = 3 fill the bins");
        assert_eq!((fit.n_queries, fit.n_regions), (25, 17050));
        assert_eq!((fit.score_lo, fit.score_hi), (7, 14));
        assert_relative_eq!(fit.match_probability, 0.060_755_021_065_774_63, epsilon = 1e-15);
        assert_relative_eq!(fit.lambda_analytic, 1.244_939_013_824_447_8, epsilon = 1e-12);
        assert_relative_eq!(fit.r_database, 1.279_741_688_307_535_4, epsilon = 1e-12);
        assert_relative_eq!(fit.k, 0.010_424_622_957_135_43, epsilon = 1e-12);

        let (_dir, mut searcher) = searcher_on_first25_protein20(5)?;
        let (params, source) = searcher.resolve_ka(None, nb342_protein20_settings())?;
        assert_eq!(params, None);
        let KaSource::Unfitted(reason) = source else { panic!("{source}") };
        assert_eq!(
            reason,
            "mismatch penalty 0.14, give-up margin 0.57: 25 calibration queries gave 64 \
             regions, but fewer than 4 score bins held 30 regions each"
        );
        Ok(())
    }

    /// A protein20 search given K scores its regions: `ka_bits` and `ka_evalue` were left
    /// empty because the pair had no encoded sequences, and every `region_evalue` was inf.
    /// BCL2 against BCL-xL shares the BH1 stretch ELFRDGVNWGRIVAFF (BCL2 136-151, BCL-xL
    /// 129-144, 1-based). Extension on the raw residues grows it to 111 residues (BCL2
    /// 93-203, BCL-xL 86-196), 74 identical and 37 not.
    ///
    /// The 111 residues, 1-based, `|` identical and `.` not:
    ///
    /// ```text
    /// BCL2    93 VHLTLRQAGDDFSRRYRRDFAEMSSQLHLTPFTARGRFATVVEELFRDGVNWGRIVAFFE 152
    ///            |...||.|||.|..||||.|....||||.||.||...|..||.||||||||||||||||.
    /// BCL-xL  86 VKQALREAGDEFELRYRRAFSDLTSQLHITPGTAYQSFEQVVNELFRDGVNWGRIVAFFS 145
    ///
    /// BCL2   153 FGGVMCVESVNREMSPLVDNIALWMTEYLNRHLHTWIQDNGGWDAFVELYG 203
    ///            |||..|||||..||..||..||.||..|||.||..|||.|||||.||||||
    /// BCL-xL 146 FGGALCVESVDKEMQVLVSRIAAWMATYLNDHLEPWIQENGGWDTFVELYG 196
    /// ```
    #[test]
    fn test_protein20_search_scores_regions() -> Result<()> {
        let (_dir, mut searcher) = searcher_on_first25_protein20(5)?;
        let ka = KaParams { k: 0.000117, r_database: 1.0 };
        searcher.set_extension(Some(ExtensionParams {
            scoring: nb342_protein20_settings().scoring,
            ka: Some(ka),
            chain_max_gap: 0,
            chain_max_shift: 0,
        }));
        let mut reader = parse_fastx_file(TEST_BLC2_FASTA)?;
        let record = reader.next().expect("one record")?;
        let (name, seq) = (String::from_utf8(record.id().to_vec())?, record.seq().to_vec());
        let query = ProteinSketch::from_protein_sequence(
            &name,
            std::str::from_utf8(&seq)?,
            5,
            1,
            "protein20",
        )?;
        let results = searcher.search(std::slice::from_ref(&query), &SearchFilters::default())?;
        let pair = results.iter().find(|r| r.target_name.contains("B2CL1_HUMAN")).unwrap();
        let region = pair.matched_regions.iter().find(|r| r.start <= 135 && r.end >= 151).unwrap();
        assert_eq!(
            (region.start, region.end, region.target_start, region.target_end),
            (92, 203, 85, 196)
        );
        assert_eq!((region.length, region.n_mismatches), (111, 37));
        assert!(region.subseq.contains("ELFRDGVNWGRIVAFF"));
        // K m n e^(-lambda S): S = 74 matches - 0.14 x 37 mismatches, BCL2's 239 residues,
        // the fixture's 9,288, and lambda from the region's own pr_same.
        let pr_same = region.pr_same.unwrap();
        assert_relative_eq!(pr_same, 0.057_006_387_285_410_354, epsilon = 1e-12);
        let lambda = karlin_altschul_lambda(pr_same, 0.14);
        let score = 74.0 - 0.14 * 37.0;
        let by_hand = 0.000117 * 239.0 * 9288.0 * (-lambda * score).exp();
        assert_relative_eq!(region.ka_evalue.unwrap(), by_hand, max_relative = 1e-9);
        assert_relative_eq!(
            region.ka_evalue.unwrap(),
            1.584_808_759_505_355_7e-38,
            max_relative = 1e-9
        );
        assert_eq!(
            (region.evalue, region.evalue_source),
            (region.ka_evalue, Some(EvalueSource::Ka))
        );
        Ok(())
    }
}
