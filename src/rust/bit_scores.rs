//! Match and mismatch scores in bits for one alphabet, from two chances: `u`, that two
//! unrelated residues fall in the same class, and `p`, that two aligned residues of related
//! proteins do.
//!
//! A match is worth log2(p / u) and a mismatch log2((1 - p) / (1 - u)): how much more often
//! related proteins show it than unrelated ones (Altschul 1991, J Mol Biol 219:555). `u` can
//! be counted from any database. `p` cannot, because which proteins in it are related is what
//! a search is for, so it is written as p = u + c (1 - u). The copy rate `c` is measured
//! beforehand on known related pairs: 0 is what chance gives and 1 is always the same class
//! (Cohen's kappa). A mismatch is then worth log2(1 - c), whatever `u` is.
//!
//! No search code calls this module.

use std::f64::consts::LN_2;

use crate::search::karlin_altschul_lambda;

/// The two scores of one alphabet, and the chances they were made from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BitScores {
    /// The chance that two unrelated residues fall in the same class.
    u: f64,
    /// The chance that two aligned residues of related proteins fall in the same class.
    p: f64,
}

impl BitScores {
    /// `None` unless `u` and `copy_rate` are both above 0 and below 1.
    pub fn new(u: f64, copy_rate: f64) -> Option<Self> {
        let is_chance = |x: f64| x > 0.0 && x < 1.0;
        let p = u + copy_rate * (1.0 - u);
        // Rounding can still take p up to 1 or down to u.
        (is_chance(u) && is_chance(copy_rate) && p > u && p < 1.0).then_some(Self { u, p })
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
        let lambda = karlin_altschul_lambda(self.u, penalty);
        (lambda > 0.0).then(|| lambda / LN_2 * (self.p - penalty * (1.0 - self.p)))
    }
}

/// The match rate between related proteins for which +1 / -`penalty` is the best scoring:
/// u e^lambda. `None` when the scoring has no positive lambda.
pub fn match_rate_suited_by(u: f64, penalty: f64) -> Option<f64> {
    let lambda = karlin_altschul_lambda(u, penalty);
    (lambda > 0.0).then(|| u * lambda.exp())
}
