//! Match and mismatch scores in bits for one alphabet, from two chances: `u`, that two
//! unrelated residues fall in the same class, and Pr(match | related), that two aligned
//! residues of related proteins do.
//!
//! A match is worth log2(Pr(match | related) / u) and a mismatch
//! log2((1 - Pr(match | related)) / (1 - u)): how much more often related proteins show it
//! than unrelated ones (Altschul 1991, J Mol Biol 219:555). `u` can be counted from any
//! database. Pr(match | related) cannot, because which proteins in it are related is what a
//! search is for, so it is written as u + copy_rate (1 - u). The copy rate is measured
//! beforehand on known related pairs ([`copy_rate`]): 0 is what chance gives and 1 is always
//! the same class. It is Cohen's kappa, κ in `docs/bit_scores/README.md`. A mismatch is then
//! worth log2(1 - copy_rate), whatever `u` is.
//!
//! No search code calls this module.

use std::collections::BTreeMap;
use std::f64::consts::LN_2;

use crate::alphabets::CANONICAL_AA;
use crate::search::karlin_altschul_lambda;

/// The smallest copy rate [`BitScores::new`] takes. Far below any real alphabet's, and large
/// enough that the match and mismatch scores keep about nine digits.
const MIN_COPY_RATE: f64 = 1e-6;

/// How often each amino acid of one protein (row) is aligned with each of another (column),
/// both in the order of [`CANONICAL_AA`].
pub type AlignedCounts = [[u32; 20]; 20];

/// Ranges of the share of identical residues, in percent. The lower end is left out of a
/// range and the upper end is in it.
pub const IDENTITY_RANGES: [(u32, u32); 4] = [(10, 20), (20, 30), (30, 40), (40, 50)];

/// The place in [`IDENTITY_RANGES`] of a share of identical residues from 0 to 1.
#[must_use]
pub fn identity_range(identity: f64) -> Option<usize> {
    IDENTITY_RANGES.iter().position(|&(low, high)| {
        identity > f64::from(low) / 100.0 && identity <= f64::from(high) / 100.0
    })
}

/// Counts the aligned amino acids of two gapped sequences. Positions where either has a gap
/// or an ambiguous residue are left out. `None` when the sequences are not equally long.
#[must_use]
pub fn aligned_counts(query: &str, target: &str) -> Option<AlignedCounts> {
    if query.len() != target.len() {
        return None;
    }
    let index =
        |residue: u8| CANONICAL_AA.iter().position(|&aa| aa == residue.to_ascii_uppercase());
    let mut counts = [[0; 20]; 20];
    for (query_residue, target_residue) in query.bytes().zip(target.bytes()) {
        if let (Some(row), Some(column)) = (index(query_residue), index(target_residue)) {
            counts[row][column] += 1;
        }
    }
    Some(counts)
}

/// The copy rate of one aligned pair: (agreement - chance) / (1 - chance), with chance from
/// the two sequences' own class shares.
///
/// `classes` holds the class of each amino acid. `None` when both sequences hold a single
/// class, the same one, since they then agree everywhere whether related or not, and when
/// nothing is aligned.
#[must_use]
pub fn copy_rate(counts: &AlignedCounts, classes: &[u8; 20]) -> Option<f64> {
    let (mut same, mut total) = (0u128, 0u128);
    // Residues of each class in the query and in the target.
    let mut shares: BTreeMap<u8, (u128, u128)> = BTreeMap::new();
    for (row, query_class) in counts.iter().zip(classes) {
        for (&n, target_class) in row.iter().zip(classes) {
            let n = u128::from(n);
            total += n;
            same += if query_class == target_class { n } else { 0 };
            shares.entry(*query_class).or_default().0 += n;
            shares.entry(*target_class).or_default().1 += n;
        }
    }
    // Both sides are multiplied by total^2, so that they stay whole numbers.
    let chance: u128 = shares.values().map(|(query, target)| query * target).sum();
    let all = total * total;
    (chance < all).then(|| ((same * total) as f64 - chance as f64) / (all - chance) as f64)
}

/// Of the `penalties` below `default`, the largest that is not above `calculated` and the
/// smallest that is above it. Either can be missing.
#[must_use]
pub fn nearest_tested(
    penalties: &[f64],
    calculated: f64,
    default: f64,
) -> (Option<f64>, Option<f64>) {
    let below = penalties.iter().copied().filter(|&c| c <= calculated && c < default);
    let above = penalties.iter().copied().filter(|&c| c > calculated && c < default);
    (below.max_by(f64::total_cmp), above.min_by(f64::total_cmp))
}

/// The two scores of one alphabet, and the chances they were made from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BitScores {
    /// The chance that two unrelated residues fall in the same class.
    u: f64,
    /// Pr(match | related): the chance that two aligned residues of related proteins do.
    match_rate: f64,
}

impl BitScores {
    /// `None` unless `u` is above 0 and below 1 and `copy_rate` from 1e-6 to below 1, or when
    /// the match rate cannot be told from `u` or from 1.
    #[must_use]
    pub fn new(u: f64, copy_rate: f64) -> Option<Self> {
        let match_rate = u + copy_rate * (1.0 - u);
        let usable = u > 0.0 && u < 1.0 && (MIN_COPY_RATE..1.0).contains(&copy_rate);
        // With u or the copy rate next to 1, rounding can take the match rate to u or to 1.
        (usable && match_rate > u && match_rate < 1.0).then_some(Self { u, match_rate })
    }

    /// Pr(match | related): the chance that two aligned residues of related proteins fall in
    /// the same class.
    #[must_use]
    pub fn match_rate(&self) -> f64 {
        self.match_rate
    }

    /// What a match is worth at the calculated penalty, in bits. Above 0.
    #[must_use]
    pub fn match_bits(&self) -> f64 {
        (self.match_rate / self.u).log2()
    }

    /// What a mismatch is worth, in bits. Below 0.
    #[must_use]
    pub fn mismatch_bits(&self) -> f64 {
        ((1.0 - self.match_rate) / (1.0 - self.u)).log2()
    }

    /// What a mismatch costs when a match is scored +1, as `--extend-mismatch-penalty` has it.
    #[must_use]
    pub fn penalty(&self) -> f64 {
        -self.mismatch_bits() / self.match_bits()
    }

    /// The average score in bits of an aligned position of related proteins. No other pair of
    /// scores in bits (with a lambda of ln 2) gives more at this `u` and match rate. It is at most the mutual information
    /// that `docs/two_letters_explainer.html` calls bits per position, because one score for
    /// every match cannot reward a rare class more.
    #[must_use]
    pub fn average_bits(&self) -> f64 {
        self.match_rate * self.match_bits() + (1.0 - self.match_rate) * self.mismatch_bits()
    }

    /// The same average when a match scores +1 and a mismatch -`penalty`, turned into bits
    /// with that scoring's own lambda. Below 0, related proteins lose score as a region
    /// grows. `None` when the scoring has no lambda above 1e-6, so that a score has no value
    /// in bits.
    #[must_use]
    pub fn average_bits_at(&self, penalty: f64) -> Option<f64> {
        let bits = match_bits_at(self.u, penalty)?;
        Some(bits * (self.match_rate - penalty * (1.0 - self.match_rate)))
    }
}

/// What a match is worth in bits when it scores +1 and a mismatch -`penalty`: lambda / ln 2.
/// `None` when the scoring has no lambda above 1e-6.
#[must_use]
pub fn match_bits_at(u: f64, penalty: f64) -> Option<f64> {
    positive_lambda(u, penalty).map(|lambda| lambda / LN_2)
}

/// The match rate between related proteins for which +1 / -`penalty` is the best scoring:
/// u e^lambda. `None` when the scoring has no lambda above 1e-6.
#[must_use]
pub fn match_rate_suited_by(u: f64, penalty: f64) -> Option<f64> {
    positive_lambda(u, penalty).map(|lambda| u * lambda.exp())
}

/// The lambda of +1 / -`penalty`, or `None` when there is none above 1e-6 (the smallest
/// that `karlin_altschul_lambda` looks for) or the penalty is not a number.
fn positive_lambda(u: f64, penalty: f64) -> Option<f64> {
    let lambda = karlin_altschul_lambda(u, penalty);
    (lambda > 0.0 && !penalty.is_nan()).then_some(lambda)
}
