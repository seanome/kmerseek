//! What chance alone produces on one diagonal (two sequences lined up without gaps at one
//! fixed offset): how often random sequences reach a score, and how often a region that does
//! so also holds a seed, the k matches in a row that give one shared k-mer.
//!
//! The model is one random walk. Each aligned position matches with probability `u`,
//! independently of the others. A match adds 1 to the score and a mismatch subtracts 2.
//! An *excursion* starts when the score rises from 0 to 1 and ends when it is back at 0 or
//! below. Three things follow from `u`:
//!
//! - lambda and K, the two constants of E = K m n e^(-lambda S), for regions that need no
//!   exact k-mer match (`lambda`, `k_unseeded`);
//! - the fraction of excursions reaching score S that also hold k matches in a row and are
//!   at S or above when, or after, that run is completed (`seed_probability`);
//! - how much faster scores fall off on one side of a seed when the extension gives up
//!   after a drop of D (`lambda_with_drop`).
//!
//! What it does not cover: `seed_probability` has no give-up margin, so for k above that
//! margin it is an upper limit on the share of excursions search finds, and it asks for one
//! shared k-mer, where search asks for `--min-shared-kmers` (2 by default); `lambda_with_drop`
//! is one side of one extension and not the whole two-sided search; sequences have no ends;
//! and an excursion is not yet a reported region (search merges extensions that touch). No
//! search code calls this module.
//!
//! lambda and K are computed directly from a formula. Everything else comes from `fall`, the
//! chance that a walk at score w falls to 0 or below before it ever reaches w + 1. Since the
//! walk only rises by 1, reaching S from w means not falling at any step in turn, so the
//! chance is a product of `rise` = 1 - fall. Near u = 2/3 the falls get close to 0 and for
//! small u the rises do, so both are kept: taking either one from 1 would lose the digits of
//! the other.

use thiserror::Error;

use crate::search::SCORE_ROUNDING;

/// Points a mismatch costs. The formulas here hold for +1 / -2 only.
const MISMATCH_COST: usize = 2;

/// The largest accepted gap between the lower and upper bound of a seed probability, and
/// the largest accepted error when it is put back into its equations, both relative.
const TOLERANCE: f64 = 1e-9;

/// The most numbers one seed probability may keep in memory: 256 MiB of f64. With the
/// allocator's own overhead the process can use about half as much again.
const MAX_STORED: usize = 1 << 25;

/// Numbers' worth of memory each score takes on top of its k coefficients.
const STORED_PER_SCORE: usize = 12;

/// The highest score or drop accepted. The longest known proteins have about 45,000
/// residues, and a region scores at most 1 per residue.
const MAX_SCORE: usize = 100_000;

/// Why the model has no answer.
#[derive(Debug, Clone, Copy, PartialEq, Error)]
pub enum ChanceError {
    /// With `u` at 2/3 or above the score does not drift down, so lambda has no positive
    /// value and long high-scoring regions are what chance does by default.
    #[error("+1/-2 scoring needs a match probability above 0 and below 2/3, got {0}")]
    MatchProbability(f64),
    /// A score, drop or k-mer size of 0, named in the message.
    #[error("the {0} must be at least 1")]
    Zero(&'static str),
    /// The chance of reaching the score is too small for a 64-bit float.
    #[error("the chance of reaching score {0} is too small to represent")]
    ScoreTooHigh(usize),
    /// A score or drop above any real protein's length, named in the message.
    #[error("the {0} must be at most {max}", max = MAX_SCORE)]
    TooLarge(&'static str),
    /// The give-up margin is negative, not a number, or as long as no real protein is.
    #[error("the give-up margin must be at least 0 and below {max}, got {0}", max = MAX_SCORE)]
    Margin(f64),
    /// The bits asked for are not a number above 0.
    #[error("bits must be a number above 0, got {0}")]
    Bits(f64),
    /// The bits asked for need a score above any real protein's length.
    #[error("{0} bits need a score above {max}", max = MAX_SCORE)]
    BitsTooHigh(f64),
    /// The score is so low that the bits formula, made for high scores, does not hold.
    #[error("those bits lead to score {0}, too low for the bits formula at this match chance")]
    ScoreTooLow(usize),
    /// The chance u^k of k matches in a row is too small for a 64-bit float.
    #[error("the chance of {0} matches in a row is too small to represent")]
    SeedTooRare(usize),
    /// `u` is so close to 2/3, or `k` so large, that the equations do not fit in memory.
    #[error(
        "no answer within tolerance for k = {k}, score {score}: u too close to 2/3 or k too large"
    )]
    NotConverged {
        /// Matches in a row that make a seed.
        k: usize,
        /// The score the region has to reach.
        score: usize,
    },
}

/// The +1/-2 score of two unrelated sequences along one diagonal.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChanceWalk {
    /// The chance that two unrelated residues match.
    u: f64,
    /// How far the average score falls per position, 2 - 3u.
    drift: f64,
    /// 1 - e^(-lambda), kept instead of e^(-lambda) so it stays accurate as u nears 2/3.
    one_minus_x: f64,
}

/// `Ok` when `value` is a usable score or drop.
fn check_size(name: &'static str, value: usize) -> Result<(), ChanceError> {
    match value {
        0 => Err(ChanceError::Zero(name)),
        1..=MAX_SCORE => Ok(()),
        _ => Err(ChanceError::TooLarge(name)),
    }
}

/// A seed probability, bounded from both sides. The bounds are for the scores left out, not
/// for rounding, which moves either by less than 1 part in 10^12 for scores up to 10,000 and
/// by up to about 1 part in 10^11 at score 100,000.
///
/// The equations run over every score up to infinity. They are cut off at `highest_score`,
/// and what happens above it is taken as "never finds a seed" for `low` and "always finds
/// one" for `high`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SeedProbability {
    /// The seed probability is at least this.
    pub low: f64,
    /// The seed probability is at most this.
    pub high: f64,
    /// The highest score with an equation of its own.
    pub highest_score: usize,
    /// The largest relative error when the solution is put back into its equations.
    pub residual: f64,
}

/// How each step of a climb can end, by the score w it starts from. The two add up to 1.
struct Steps {
    /// The chance of falling to 0 or below before reaching w + 1. 1 at w = 0, where a walk
    /// has ended.
    fall: Vec<f64>,
    /// The chance of reaching w + 1 first.
    rise: Vec<f64>,
}

impl ChanceWalk {
    /// `u` is the chance that two unrelated positions match.
    pub fn new(u: f64) -> Result<Self, ChanceError> {
        // One rounding instead of two, so a drift close to 0 keeps its digits.
        let drift = (-3.0f64).mul_add(u, 2.0);
        // 3u is rounded here on purpose: the f64 nearest 2/3 lies just below it and must be
        // refused like 2/3 itself. Written so that NaN fails too.
        if !(u > 0.0 && 3.0 * u < 2.0) {
            return Err(ChanceError::MatchProbability(u));
        }
        // x = e^(-lambda) = (sqrt((1+3u)/(1-u)) - 1) / 2 solves u/x + (1-u)x^2 = 1.
        // 1 - x is rearranged so that nothing nearly equal is subtracted near u = 2/3.
        let root = Self::root(u);
        let one_minus_x = 2.0 * drift / ((1.0 - u) * (3.0 + root));
        Ok(Self { u, drift, one_minus_x })
    }

    fn root(u: f64) -> f64 {
        ((1.0 + 3.0 * u) / (1.0 - u)).sqrt()
    }

    /// e^(-lambda), rearranged so that nothing nearly equal is subtracted near u = 0.
    fn x(&self) -> f64 {
        2.0 * self.u / ((1.0 - self.u) * (1.0 + Self::root(self.u)))
    }

    /// lambda: one more point makes a chance region e^lambda times rarer. Its unit is nats
    /// (natural-log units) per point.
    pub fn lambda(&self) -> f64 {
        if self.one_minus_x < 0.5 {
            -(-self.one_minus_x).ln_1p()
        } else {
            -self.x().ln()
        }
    }

    /// K for regions that need no exact k-mer match: (1-u)(1-x^3)(3u/x - 2), x = e^(-lambda).
    ///
    /// The same number as `evalue::karlin_altschul_k_theory(u, 2.0)`: from
    /// u/x + (1-u)x^2 = 1 it follows that (1-u)(1-x^3) = 1 - x.
    /// That function has no K within about 3 in 10^7 of u = 2/3, where it takes lambda as 0.
    pub fn k_unseeded(&self) -> f64 {
        if self.one_minus_x < 0.5 {
            // 3u/x - 2 = (3u - 2x)/x, and 3u - 2x = 2(1 - x) - (2 - 3u).
            self.one_minus_x * (2.0 * self.one_minus_x - self.drift) / self.x()
        } else {
            // For small u that subtracts two numbers near 2. u/x = (1-u)(1 + root)/2 does not.
            self.one_minus_x * (1.5 * (1.0 - self.u) * (1.0 + Self::root(self.u)) - 2.0)
        }
    }

    /// The bits of a region that scores `score`: (lambda S - ln K) / ln 2, with this model's
    /// own lambda and K. Searching m x n positions expects m n / 2^bits such regions. The
    /// formula is for high scores. Close to u = 2/3 it is far too generous for low ones, and
    /// this method does not refuse them. `score_for_bits` does.
    pub fn bits(&self, score: usize) -> f64 {
        (self.lambda() * score as f64 - self.k_unseeded().ln()) / std::f64::consts::LN_2
    }

    /// The lowest score worth at least `bits`. It is also the length of the shortest region
    /// that can be worth `bits`, one without a mismatch.
    ///
    /// An error when lambda times that score is below 1: chance regions have then not become
    /// even e times rarer, so the score is not yet high in the formula's sense. Just above
    /// that limit the formula still promises up to 0.7 bits too many; from lambda S = 3 on it
    /// is off by less than 0.1.
    pub fn score_for_bits(&self, bits: f64) -> Result<usize, ChanceError> {
        if !(bits > 0.0 && bits.is_finite()) {
            return Err(ChanceError::Bits(bits));
        }
        let score = (bits * std::f64::consts::LN_2 + self.k_unseeded().ln()) / self.lambda();
        let mut score = score.ceil().clamp(1.0, (MAX_SCORE + 1) as f64) as usize;
        // The quotient is rounded, so `ceil` can land one score too high or too low.
        while score > 1 && self.bits(score - 1) >= bits {
            score -= 1;
        }
        while score <= MAX_SCORE && self.bits(score) < bits {
            score += 1;
        }
        if score > MAX_SCORE {
            return Err(ChanceError::BitsTooHigh(bits));
        }
        if self.lambda() * (score as f64) < 1.0 {
            return Err(ChanceError::ScoreTooLow(score));
        }
        Ok(score)
    }

    /// The steps of a climb from every score in 0..=top.
    ///
    /// From w the walk goes up with u, or down to w - 2 with 1 - u and must then climb two
    /// steps to be back at w. With d the chance of falling in one of those two steps,
    /// fall(w) = (1-u) (d + (1-d) fall(w)), solved for fall(w).
    fn steps(&self, top: usize) -> Steps {
        let mut fall = vec![1.0; top + 1];
        let mut rise = vec![0.0; top + 1];
        for w in 1..=top {
            let on_the_way = if w > MISMATCH_COST { either(fall[w - 2], fall[w - 1]) } else { 1.0 };
            let lost = (1.0 - self.u) * on_the_way;
            fall[w] = lost / (self.u + lost);
            rise[w] = self.u / (self.u + lost);
        }
        Steps { fall, rise }
    }

    /// The chance that a walk starting at 0 goes up and reaches `score` before it is back
    /// at 0 or below.
    pub fn reach_probability(&self, score: usize) -> Result<f64, ChanceError> {
        check_size("score", score)?;
        let reach = self.steps(score - 1).rise[1..].iter().fold(self.u, |p, rise| p * rise);
        if reach < f64::MIN_POSITIVE {
            return Err(ChanceError::ScoreTooHigh(score));
        }
        Ok(reach)
    }

    /// The chance that one side of an extension sets a new best score before it has dropped
    /// `drop` points below its current best.
    ///
    /// Put the best score at height `drop` and the stop at height 0: this is one climb.
    pub fn new_best_probability(&self, drop: usize) -> Result<f64, ChanceError> {
        check_size("drop", drop)?;
        Ok(self.steps(drop).rise[drop])
    }

    /// lambda for the score gained on one side of an extension that stops once it has
    /// dropped `drop` points. Above `lambda`, up to rounding, and closer to it for larger
    /// drops.
    pub fn lambda_with_drop(&self, drop: usize) -> Result<f64, ChanceError> {
        check_size("drop", drop)?;
        let steps = self.steps(drop);
        let (stop, new_best) = (steps.fall[drop], steps.rise[drop]);
        // -ln(new_best), from whichever of the two is small and so has its digits.
        Ok(if stop < 0.5 { -(-stop).ln_1p() } else { -new_best.ln() })
    }

    /// Of the excursions that reach `score`, the fraction that also hold a seed, `k` matches
    /// in a row: the run of k is completed, and the score is at `score` or above at that
    /// moment or later in the same excursion.
    ///
    /// At a give-up margin of 8 and k above 8 this is an upper limit on the share of these
    /// excursions in which search finds a region that scores `score`: one whose score drops by
    /// more than the margin on the way is cut short there, which is common for u near 2/3. It
    /// is not a limit on the number of regions. Near u = 2/3 one excursion can hold several.
    ///
    /// A run of k gives one shared k-mer. Search asks for 2 per pair by default, which one
    /// run of k + 1 gives, so use k + 1 for a region that has to pass on its own.
    /// Two separate runs of k pass too, so this is slightly low.
    ///
    /// The run may be completed after `score` was first reached, so the walk is followed
    /// until the excursion ends and not only to its first arrival at `score`.
    pub fn seed_probability(&self, k: usize, score: usize) -> Result<SeedProbability, ChanceError> {
        if k == 0 {
            return Err(ChanceError::Zero("k-mer size"));
        }
        if self.u.powf(k as f64) < f64::MIN_POSITIVE {
            return Err(ChanceError::SeedTooRare(k));
        }
        let reach = ReachFrom::new(self, score)?;
        let not_converged = ChanceError::NotConverged { k, score };
        // Going s points above `score` has a chance of about e^(-lambda s); 28 nats is 7e-13.
        let mut above = (28.0 / self.lambda()).ceil() as usize + k;
        let highest = MAX_STORED / (k + STORED_PER_SCORE);
        if score.max(k) >= highest {
            return Err(not_converged);
        }
        loop {
            let top = (score.max(k) + above).min(highest);
            let found = SeedEquations { u: self.u, k, top, reach: &reach }.solve();
            if found.high - found.low <= TOLERANCE * found.low && found.residual <= TOLERANCE {
                return Ok(found);
            }
            if top == highest {
                return Err(not_converged);
            }
            above *= 2;
        }
    }
}

/// The most mismatches a region of `length` positions can hold and still score `score`, or
/// `None` when even a region without mismatches is too short.
///
/// Turning a match into a mismatch loses the +1 and costs 2 more, so each one costs 3.
pub fn mismatches_allowed(length: usize, score: usize) -> Option<usize> {
    Some(length.checked_sub(score)? / (1 + MISMATCH_COST))
}

/// The chance that at least one of two independent events of chance `a` and `b` happens.
fn either(a: f64, b: f64) -> f64 {
    a + (1.0 - a) * b
}

/// The score drop at which an extension with give-up margin `xdrop` stops.
///
/// `search::positions_kept` stops when the score is more than `xdrop` below its best, and
/// with +1/-2 scoring scores are whole numbers, so a margin of 8 stops at a drop of 9. Like
/// the search, it takes a margin within `SCORE_ROUNDING` of a whole number as that number.
pub fn stopping_drop(xdrop: f64) -> Result<usize, ChanceError> {
    let margin = xdrop + SCORE_ROUNDING;
    if xdrop < 0.0 || !(0.0..MAX_SCORE as f64).contains(&margin) {
        return Err(ChanceError::Margin(xdrop));
    }
    Ok(margin.floor() as usize + 1)
}

/// The chance of reaching `score` from each height, divided by the chance of reaching it
/// from a fresh start, so that rare scores do not underflow.
struct ReachFrom {
    /// Index w holds height w, for 0..=score.
    by_height: Vec<f64>,
}

impl ReachFrom {
    fn new(walk: &ChanceWalk, score: usize) -> Result<Self, ChanceError> {
        let start = walk.reach_probability(score)?;
        let rise = walk.steps(score).rise;
        let mut by_height = vec![0.0; score + 1];
        by_height[score] = 1.0 / start;
        for w in (1..score).rev() {
            by_height[w] = by_height[w + 1] * rise[w];
        }
        Ok(Self { by_height })
    }

    fn at(&self, height: usize) -> f64 {
        self.by_height[height.min(self.by_height.len() - 1)]
    }

    fn certain(&self) -> f64 {
        self.by_height[self.by_height.len() - 1]
    }
}

/// The equations for g(w), the chance that a walk at score w whose last step was a mismatch
/// still completes a run of k and is then at S or above. Dividing by the chance of reaching
/// S at all (as `ReachFrom` does) makes g(0) the seed probability.
///
/// Look at the next run. Either it has k matches, and `reach` takes over at w + k. Or it has
/// j < k matches and a mismatch, and the walk is at w + j - 2 with nothing gained:
///
/// g(w) = u^k reach(w + k) + (1-u) sum over j < k of u^j g(w + j - 2),  g(w <= 0) = 0.
struct SeedEquations<'a> {
    u: f64,
    k: usize,
    /// The highest score that gets an equation.
    top: usize,
    reach: &'a ReachFrom,
}

/// One equation after substitution: g(w) = low + ups[0] g(w+1) + ups[1] g(w+2) + ...
/// `high` replaces `low` when everything above `top` counts as finding a seed.
#[derive(Clone)]
struct Row {
    low: f64,
    high: f64,
    ups: Vec<f64>,
}

impl SeedEquations<'_> {
    /// The chance of j matches and then a mismatch.
    fn run_then_mismatch(&self, j: usize) -> f64 {
        (1.0 - self.u) * self.u.powi(j as i32)
    }

    fn seeded(&self, w: usize) -> f64 {
        self.u.powi(self.k as i32) * self.reach.at(w + self.k)
    }

    /// The longest run without a seed, k - 1, minus the mismatch: how far up g(w) refers.
    fn width(&self) -> usize {
        (self.k - 1).saturating_sub(MISMATCH_COST)
    }

    /// Substitute the two rows below into the equation for w, then solve it for g(w).
    ///
    /// `leaves` is the chance of leaving the equations (a seed, the end, or above `top`).
    /// All chances out of w add up to 1, so 1 - stay is `leaves` plus the ups. Adding them
    /// up avoids subtracting two nearly equal numbers when u is close to 2/3.
    fn row(&self, w: usize, below: [&Row; 2], leaves_below: [f64; 2]) -> (Row, f64) {
        // steps[i] is the coefficient of g(w - 2 + i).
        let mut steps: Vec<f64> = (0..self.width() + 3)
            .map(|j| if j < self.k { self.run_then_mismatch(j) } else { 0.0 })
            .collect();
        let mut leaves = self.u.powi(self.k as i32);
        let mut low = self.seeded(w);
        let mut high = low;
        for (i, step) in steps.iter_mut().enumerate().skip(3) {
            if w + i - MISMATCH_COST > self.top {
                leaves += *step;
                high += *step * self.reach.certain();
                *step = 0.0;
            }
        }
        for i in 0..MISMATCH_COST {
            let share = steps[i];
            low += share * below[i].low;
            high += share * below[i].high;
            leaves += share * leaves_below[i];
            for (up, coefficient) in below[i].ups.iter().enumerate() {
                steps[i + 1 + up] += share * coefficient;
            }
        }
        let not_stay = leaves + steps[3..].iter().sum::<f64>();
        let ups = steps[3..].iter().map(|s| s / not_stay).collect();
        (Row { low: low / not_stay, high: high / not_stay, ups }, leaves / not_stay)
    }

    /// Every row from 1 to `top`, each in terms of higher scores only.
    fn eliminate(&self) -> Vec<Row> {
        // Scores 0 and below: the excursion is over, nothing is found and all leave.
        let ended = Row { low: 0.0, high: 0.0, ups: vec![0.0; self.width()] };
        let mut rows = Vec::with_capacity(self.top + MISMATCH_COST);
        rows.extend([ended.clone(), ended]);
        let mut leaves = Vec::with_capacity(self.top + MISMATCH_COST);
        leaves.extend([1.0, 1.0]);
        for w in 1..=self.top {
            let (row, leaving) = self.row(w, [&rows[w - 1], &rows[w]], [leaves[w - 1], leaves[w]]);
            rows.push(row);
            leaves.push(leaving);
        }
        rows.split_off(MISMATCH_COST)
    }

    /// g(0), g(1), ..., g(top), with g(0) = 0 because a walk back at 0 has ended.
    fn back_substitute(&self, rows: &[Row], constant: impl Fn(&Row) -> f64) -> Vec<f64> {
        let mut g = vec![0.0; self.top + 1];
        for (i, row) in rows.iter().enumerate().rev() {
            let above = &g[i + 2..];
            let from_above: f64 = row.ups.iter().zip(above).map(|(c, v)| c * v).sum();
            g[i + 1] = constant(row) + from_above;
        }
        g
    }

    /// The right side of the equation at w, with `above` standing in for g above `top`.
    fn right_side(&self, w: usize, g: &[f64], above: f64) -> f64 {
        let unseeded: f64 = (0..self.k)
            .filter(|j| w + j > MISMATCH_COST)
            .map(|j| self.run_then_mismatch(j) * g.get(w + j - MISMATCH_COST).unwrap_or(&above))
            .sum();
        self.seeded(w) + unseeded
    }

    fn residual(&self, g: &[f64], above: f64) -> f64 {
        (1..=self.top)
            .map(|w| (g[w] / self.right_side(w, g, above) - 1.0).abs())
            // f64::max would drop a NaN; infinity fails the tolerance instead.
            .map(|error| if error.is_nan() { f64::INFINITY } else { error })
            .fold(0.0, f64::max)
    }

    fn solve(&self) -> SeedProbability {
        let rows = self.eliminate();
        let low = self.back_substitute(&rows, |row| row.low);
        let high = self.back_substitute(&rows, |row| row.high);
        let certain = self.reach.certain();
        SeedProbability {
            low: self.right_side(0, &low, 0.0),
            high: self.right_side(0, &high, certain),
            highest_score: self.top,
            residual: self.residual(&low, 0.0).max(self.residual(&high, certain)),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// g(20) is made 1 part in 10^6 too large. The equation at w = 20 holds g(20) itself,
    /// for two matches and a mismatch, chance u^2 (1-u) = 1/8, so 1/8 of the error is on
    /// both sides and 7/8 of it is left.
    #[test]
    fn the_residual_measures_an_error_in_the_solution() {
        let walk = ChanceWalk::new(0.5).unwrap();
        let reach = ReachFrom::new(&walk, 30).unwrap();
        let equations = SeedEquations { u: 0.5, k: 18, top: 107, reach: &reach };
        let mut g = equations.back_substitute(&equations.eliminate(), |row| row.low);
        assert!(equations.residual(&g, 0.0) < 1e-14);
        g[20] *= 1.0 + 1e-6;
        let residual = equations.residual(&g, 0.0);
        assert!((residual / 0.875e-6 - 1.0).abs() < 1e-5, "{residual:e}");
    }
}
