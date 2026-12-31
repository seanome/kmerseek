//! Random walks that check two formulas of `chance_regions` by counting: the seed probability
//! and lambda with a stop.
//!
//! Nothing here uses `chance_regions`. The walks come from the scoring rule alone: each
//! aligned position matches with probability `u`, independently of the others, a match adds
//! 1 to the score and a mismatch subtracts 2. `examples/chance_region_simulation.rs` puts the
//! counts next to the formulas. Search does not call this module. It is public only for that
//! program, and its functions take types of `rand` 0.8, so it is not a stable interface.
//!
//! Two things are counted:
//!
//! - of the excursions (from the step 0 to 1 until the score is back at 0 or below) that
//!   reach a score S, how many hold a seed (`Excursions`). A seed is k matches in a row. It
//!   counts only if the score is at S or above when the run is completed, or later in the
//!   same excursion;
//! - how many points one side of an extension gains before it has dropped D points below its
//!   best score (`SideCounts`).
//!
//! The excursions have no give-up margin: they go on until the score is back at 0 or
//! below. Sequences have no ends.
//!
//! # Drawing excursions that reach a high score
//!
//! Few excursions reach S, so they are drawn with a higher match chance, u e^lambda, until
//! they reach S or end. Those that end first are thrown away. The others go on with the true
//! `u`. Lambda is the positive number for which u e^lambda and (1-u) e^(-2 lambda) add up to 1.
//!
//! The excursions that are kept are drawn as often, relative to each other, as with
//! the true `u`. A step of +1 is drawn e^lambda times too often and a step of -2 is drawn
//! e^(-2 lambda) times too often, so a walk that has climbed to a score of w is drawn
//! e^(lambda w) times too often, whatever its steps were. The score only rises by 1, so every
//! walk arrives at exactly S, never above it, and all kept walks share the factor
//! e^(lambda S).

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

/// Points a mismatch costs. `walks_end` and `raised_match_chance` hold for 2 only.
const MISMATCH_COST: i64 = 2;

/// Random numbers for one piece of work. Two different `stream`s of one `random_seed` never share
/// numbers (ChaCha counts them separately), so pieces can run at the same time and in any
/// order with the same result.
#[must_use]
pub fn random_stream(random_seed: u64, stream: u64) -> ChaCha8Rng {
    let mut rng = ChaCha8Rng::seed_from_u64(random_seed);
    rng.set_stream(stream);
    rng
}

/// The most pieces a case can have before its random streams run into those of the next.
pub const MOST_PIECES: u64 = 1_000;

/// The number of the random stream for one piece of a case, so that no two pieces of any cases
/// share random numbers. Cases are numbered from 0. Adding a case in the middle changes the
/// numbers drawn for all cases after it.
///
/// # Panics
///
/// When `piece` is `MOST_PIECES` or more.
#[must_use]
pub fn stream_number(case: usize, piece: u64) -> u64 {
    assert!(piece < MOST_PIECES, "a case can have at most {MOST_PIECES} pieces");
    case as u64 * MOST_PIECES + piece
}

/// Whether the score falls on average, by 2 - 3u per position, so that every walk ends.
fn walks_end(u: f64) -> bool {
    u > 0.0 && 3.0 * u < 2.0
}

/// The match chance u e^lambda with which excursions are drawn until they reach the score.
///
/// Found by halving an interval, not with the formula in `chance_regions`, so that a mistake
/// there cannot carry over. Right to about 1 part in 10^8 next to u = 2/3 and far closer
/// elsewhere.
///
/// `None` when `u` is not above 0 and below 2/3: walks may then never end, and there is no
/// lambda. Also `None` below the smallest normal `f64`, 2.2e-308: a little lower, 1/u overflows.
pub(crate) fn raised_match_chance(u: f64) -> Option<f64> {
    if !walks_end(u) || u < f64::MIN_POSITIVE {
        return None;
    }
    // With y = e^lambda the sum is u y + (1-u) / y^2. It is 1 at y = 1, falls until
    // y^3 = 2 (1-u) / u, then rises, and is above 1 again at y = 1/u.
    let sum = |y: f64| u * y + (1.0 - u) / (y * y);
    let (mut low, mut high) = ((2.0 * (1.0 - u) / u).cbrt(), 1.0 / u);
    for _ in 0..200 {
        let middle = 0.5 * (low + high);
        if sum(middle) < 1.0 {
            low = middle;
        } else {
            high = middle;
        }
    }
    Some(u * high)
}

/// What one excursion that reached the score held.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Held {
    /// k matches in a row, with the score at S or above when the run was completed or later.
    pub seed: bool,
    /// k matches in a row by the time the score first reached S. Too strict a count, kept to
    /// show that the comparison can tell a wrong count from the right one.
    pub seed_on_arrival: bool,
}

/// Follows one excursion and returns what it held, or `None` when it ended before `score`.
///
/// `next_match` gives the next position, true for a match, and is told whether the score has
/// been reached. The walk stops as soon as the answer can no longer change. `k` and `score` have
/// to be at least 1, which `Excursions::draw_with` checks.
pub(crate) fn follow_excursion(
    k: usize,
    score: i64,
    mut next_match: impl FnMut(bool) -> bool,
) -> Option<Held> {
    let (mut now, mut run, mut seed) = (0, 0, false);
    let mut arrived: Option<bool> = None;
    loop {
        if next_match(arrived.is_some()) {
            now += 1;
            run += 1;
            seed |= run >= k;
        } else {
            now -= MISMATCH_COST;
            run = 0;
        }
        if now >= score {
            let seed_on_arrival = *arrived.get_or_insert(seed);
            if seed {
                return Some(Held { seed, seed_on_arrival });
            }
        }
        if now <= 0 {
            return arrived.map(|seed_on_arrival| Held { seed: false, seed_on_arrival });
        }
    }
}

/// The excursions to draw: match chance, seed length and the score to reach.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Excursions {
    /// The chance that two unrelated residues match.
    pub u: f64,
    /// Matches in a row that make a seed.
    pub k: usize,
    /// The score S that an excursion has to reach to be counted.
    pub score: i64,
}

/// When to stop drawing excursions.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Until {
    /// After this many walks from score 0, whether or not they reached the score.
    Drawn(u64),
    /// After this many excursions that reached the score.
    Reached(u64),
}

/// Counts of excursions.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct SeedCounts {
    /// Walks started from score 0. In some the first position is already a mismatch.
    /// `Excursions::draw` raises the match chance, so `reached` / `drawn` is not the chance
    /// that a walk with the true `u` reaches the score. That chance is far smaller.
    pub drawn: u64,
    /// Those that reached the score.
    pub reached: u64,
    /// Of the ones that reached it, those that held a seed: k matches in a row, with the score
    /// at S or above when the run was completed, or later in the same excursion.
    pub seeded: u64,
    /// Of the ones that reached it, those that held k matches in a row by the time the score
    /// first reached S. Too strict a count, kept to show that the comparison can tell a wrong
    /// count from the right one.
    pub seeded_on_arrival: u64,
}

impl SeedCounts {
    /// The counts of two separate pieces of work together.
    #[must_use]
    pub fn plus(self, other: Self) -> Self {
        Self {
            drawn: self.drawn + other.drawn,
            reached: self.reached + other.reached,
            seeded: self.seeded + other.seeded,
            seeded_on_arrival: self.seeded_on_arrival + other.seeded_on_arrival,
        }
    }

    fn add(&mut self, held: Option<Held>) {
        self.drawn += 1;
        if let Some(held) = held {
            self.reached += 1;
            self.seeded += u64::from(held.seed);
            self.seeded_on_arrival += u64::from(held.seed_on_arrival);
        }
    }
}

impl Excursions {
    /// Draws excursions with the raised match chance until they reach the score.
    ///
    /// This can take very long for `u` close to 2/3 together with a large `k`. The score then
    /// hardly falls on average, and an excursion without a seed is followed back to 0.
    ///
    /// # Panics
    ///
    /// When `u` is not above 0 and below 2/3, or is below the smallest normal `f64`, 2.2e-308.
    /// Also when `k` is 0 or `score` is below 1.
    pub fn draw(&self, until: Until, rng: &mut impl Rng) -> SeedCounts {
        let raised = raised_match_chance(self.u)
            .unwrap_or_else(|| panic!("no raised match chance for u = {}", self.u));
        self.draw_with(raised, until, rng)
    }

    /// Draws excursions with match chance `before` until they reach the score and `u` after.
    /// With `before` equal to `u` nothing is raised, which is slow for high scores.
    pub(crate) fn draw_with(&self, before: f64, until: Until, rng: &mut impl Rng) -> SeedCounts {
        assert!(self.k > 0 && self.score > 0, "k and the score must be at least 1");
        let mut counts = SeedCounts::default();
        while match until {
            Until::Drawn(n) => counts.drawn < n,
            Until::Reached(n) => counts.reached < n,
        } {
            counts.add(follow_excursion(self.k, self.score, |reached| {
                rng.gen_bool(if reached { self.u } else { before })
            }));
        }
        counts
    }
}

/// Points gained on one side of an extension: its best score when it has dropped `drop`
/// points below that best. `next_match` gives the next position, true for a match. `drop` has
/// to be at least 1, which `SideCounts::draw` checks.
pub(crate) fn one_side(drop: i64, mut next_match: impl FnMut() -> bool) -> u64 {
    let (mut gained, mut below) = (0, 0);
    while below < drop {
        match (next_match(), below) {
            (true, 0) => gained += 1,
            (true, _) => below -= 1,
            (false, _) => below += MISMATCH_COST,
        }
    }
    gained
}

/// Sums over many sides, enough for the mean gain and its standard error.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct SideCounts {
    /// Sides walked.
    pub sides: u64,
    /// Points gained by all of them together.
    pub gained: u64,
    /// The sum of the squared gains.
    pub gained_squared: u64,
}

impl SideCounts {
    /// Walks `sides` sides that stop at a drop of `drop`.
    ///
    /// # Panics
    ///
    /// When `u` is not above 0 and below 2/3, or `drop` is below 1.
    pub fn draw(u: f64, drop: i64, sides: u64, rng: &mut impl Rng) -> Self {
        assert!(walks_end(u), "u must be above 0 and 3u below 2, got {u}");
        assert!(drop > 0, "the drop must be at least 1");
        let mut counts = Self { sides, ..Self::default() };
        for _ in 0..sides {
            let gained = one_side(drop, || rng.gen_bool(u));
            counts.gained += gained;
            counts.gained_squared += gained * gained;
        }
        counts
    }

    /// The counts of two separate pieces of work together.
    #[must_use]
    pub fn plus(self, other: Self) -> Self {
        Self {
            sides: self.sides + other.sides,
            gained: self.gained + other.gained,
            gained_squared: self.gained_squared + other.gained_squared,
        }
    }

    /// The mean number of points gained per side. Not a number when there are no sides.
    #[must_use]
    pub fn mean_gain(&self) -> f64 {
        self.gained as f64 / self.sides as f64
    }

    /// The chance q of one more new best score. Each side makes new best scores until it
    /// stops, so of `gained + sides` attempts `gained` were new best scores.
    /// Not a number when there are no sides.
    #[must_use]
    pub fn new_best_chance(&self) -> f64 {
        self.gained as f64 / (self.gained + self.sides) as f64
    }

    /// Lambda for the points gained on one side, -ln(q). It includes the stop, so compare it
    /// with `ChanceWalk::lambda_with_drop` and not with `ChanceWalk::lambda`. Infinite when no
    /// point was gained, and not a number when there are no sides.
    #[must_use]
    pub fn lambda_with_drop(&self) -> f64 {
        -self.new_best_chance().ln()
    }

    /// The standard error of `lambda_with_drop`, from the spread of the gains that were drawn
    /// and not from a formula for that spread. With m the mean gain, lambda = ln(1 + 1/m),
    /// which changes by 1 / (m (1+m)) per unit of m. Needs at least two sides and one point
    /// gained.
    #[must_use]
    pub fn lambda_error(&self) -> f64 {
        let (n, mean) = (self.sides as f64, self.mean_gain());
        let variance = (self.gained_squared as f64 / n - mean * mean) * n / (n - 1.0);
        (variance / n).sqrt() / (mean * (1.0 + mean))
    }
}
