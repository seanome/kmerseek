//! Match and mismatch scores in bits for one alphabet, from two chances: `u`, that two
//! unrelated residues fall in the same class, and `p`, that two aligned residues of related
//! proteins do.
//!
//! A match is worth log2(p / u) and a mismatch log2((1 - p) / (1 - u)): how much more often
//! related proteins show it than unrelated ones (Altschul 1991, J Mol Biol 219:555). `u` can
//! be counted from any database. `p` cannot, because which proteins in it are related is what
//! a search is for, so it is written as p = u + c (1 - u). The copy rate `c` is measured
//! beforehand on known related pairs (`copy_rate`): 0 is what chance gives and 1 is always the
//! same class. It is Cohen's kappa, and `docs/bit_scores/README.md` writes it κ. A mismatch
//! is then worth log2(1 - c), whatever `u` is.
//!
//! No search code calls this module.

use std::collections::BTreeMap;
use std::f64::consts::LN_2;

use crate::search::karlin_altschul_lambda;

/// The 20 amino acids, in the order of the rows and columns of [`AlignedCounts`].
pub const AMINO_ACIDS: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";

/// The smallest copy rate [`BitScores::new`] takes. Far below any real alphabet's, and large
/// enough that the match and mismatch scores keep about nine digits.
const MIN_COPY_RATE: f64 = 1e-6;

/// How often each amino acid of one protein (row) is aligned with each of another (column).
pub type AlignedCounts = [[u32; 20]; 20];

/// Counts the aligned amino acids of two gapped sequences of equal length. Positions where
/// either has a gap or an ambiguous residue are left out.
pub fn aligned_counts(query: &str, target: &str) -> AlignedCounts {
    let index = |residue: u8| AMINO_ACIDS.iter().position(|&aa| aa == residue.to_ascii_uppercase());
    let mut counts = [[0; 20]; 20];
    for (q, t) in query.bytes().zip(target.bytes()) {
        if let (Some(q), Some(t)) = (index(q), index(t)) {
            counts[q][t] += 1;
        }
    }
    counts
}

/// The copy rate of one aligned pair: (agreement - chance) / (1 - chance), with chance from
/// the two sequences' own class shares. `classes` holds the class of each amino acid. `None`
/// when both sequences hold a single class, the same one, since they then agree everywhere
/// whether related or not, and when nothing is aligned.
pub fn copy_rate(counts: &AlignedCounts, classes: &[u8; 20]) -> Option<f64> {
    let (mut same, mut total) = (0u64, 0u64);
    let mut shares: BTreeMap<u8, (u64, u64)> = BTreeMap::new();
    for (row, q) in counts.iter().zip(classes) {
        for (&n, t) in row.iter().zip(classes) {
            let n = u64::from(n);
            total += n;
            same += if q == t { n } else { 0 };
            shares.entry(*q).or_default().0 += n;
            shares.entry(*t).or_default().1 += n;
        }
    }
    // Both sides are multiplied by total^2, so that they stay whole numbers.
    let chance: u64 = shares.values().map(|(q, t)| q * t).sum();
    let all = total * total;
    (chance < all).then(|| ((same * total) as f64 - chance as f64) / (all - chance) as f64)
}

/// The two scores of one alphabet, and the chances they were made from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BitScores {
    /// The chance that two unrelated residues fall in the same class.
    u: f64,
    /// The chance that two aligned residues of related proteins fall in the same class.
    p: f64,
}

impl BitScores {
    /// `None` unless `u` is above 0 and below 1 and `copy_rate` from 1e-6 to below 1.
    pub fn new(u: f64, copy_rate: f64) -> Option<Self> {
        let p = u + copy_rate * (1.0 - u);
        let usable = u > 0.0 && u < 1.0 && (MIN_COPY_RATE..1.0).contains(&copy_rate);
        // With u or the copy rate next to 1, rounding can take p up to 1.
        (usable && p < 1.0).then_some(Self { u, p })
    }

    /// The chance that two aligned residues of related proteins fall in the same class.
    pub fn match_rate(&self) -> f64 {
        self.p
    }

    /// What a match is worth, in bits. Above 0.
    pub fn match_bits(&self) -> f64 {
        (self.p / self.u).log2()
    }

    /// What a mismatch is worth, in bits. Below 0.
    pub fn mismatch_bits(&self) -> f64 {
        ((1.0 - self.p) / (1.0 - self.u)).log2()
    }

    /// What a mismatch costs when a match is scored +1, as `--extend-mismatch-penalty` has it.
    pub fn penalty(&self) -> f64 {
        -self.mismatch_bits() / self.match_bits()
    }

    /// The average bits per aligned position of related proteins. No other pair of scores
    /// gives more at this `u` and `p`.
    pub fn bits_per_position(&self) -> f64 {
        self.p * self.match_bits() + (1.0 - self.p) * self.mismatch_bits()
    }

    /// The same average when a match scores +1 and a mismatch -`penalty`, turned into bits
    /// with that scoring's own lambda. Below 0, related proteins lose score as a region
    /// grows. `None` when the scoring has no positive lambda, so that a score has no value
    /// in bits.
    pub fn bits_per_position_at(&self, penalty: f64) -> Option<f64> {
        let lambda = positive_lambda(self.u, penalty)?;
        Some(lambda / LN_2 * (self.p - penalty * (1.0 - self.p)))
    }
}

/// The match rate between related proteins for which +1 / -`penalty` is the best scoring:
/// u e^lambda. `None` when the scoring has no positive lambda.
pub fn match_rate_suited_by(u: f64, penalty: f64) -> Option<f64> {
    positive_lambda(u, penalty).map(|lambda| u * lambda.exp())
}

/// The lambda of +1 / -`penalty`, or `None` when there is none above 1e-6 (the smallest
/// that `karlin_altschul_lambda` looks for) or the penalty is
/// not a number.
fn positive_lambda(u: f64, penalty: f64) -> Option<f64> {
    let lambda = karlin_altschul_lambda(u, penalty);
    (lambda > 0.0 && !penalty.is_nan()).then_some(lambda)
}
