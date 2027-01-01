//! Checks `chance_regions`, the seed probability and the stop at a drop by calculations that
//! share none of its equations.
//!
//! `follow` moves the chances of every (score, current run of matches) state one position
//! at a time until no walk is left. It uses only the scoring rule and the definition of a
//! seed, so agreement with it is evidence that the equations are the right ones.

use approx::assert_relative_eq;
use rstest::rstest;

use crate::chance_regions::{mismatches_allowed, stopping_drop, ChanceError, ChanceWalk};
use crate::evalue::karlin_altschul_k_theory;
use crate::search::{karlin_altschul_lambda, DEFAULT_XDROP};

/// Match probabilities of eight alphabets at the amino acid frequencies of the *E. coli*
/// proteins, from the lowest to the highest that +1/-2 scoring supports. Copied from
/// `docs/chance_regions/alphabets.tsv`.
const ALPHABET_U: [f64; 8] = [
    0.061201, // protein20
    0.145791, // sdm12
    0.235321, // dayhoff6
    0.301629, // aro_hyd_chg_pol4
    0.403180, // gbmr4
    0.439031, // gbmr7
    0.507572, // hp_lehninger2
    0.515676, // hp_kyte_doolittle2
];

/// What became of all excursions from a fresh start, as chances per start.
#[derive(Debug, Default)]
struct Followed {
    reached: f64,
    /// Seeded, and at the score or above at or after the seed was completed.
    seeded: f64,
    /// Seeded no later than the first arrival at the score.
    seeded_on_arrival: f64,
    /// Walks not yet ended, or too high to follow, when the calculation stopped.
    unresolved: f64,
}

/// Where a walk is: its score, the matches since its last mismatch (at most k), whether it
/// has had k in a row and whether it has reached the score.
type State = (usize, usize, bool, bool);

/// Follows the chances of all walks. To count scores that almost no walk reaches, each
/// chance can be stored times e^(tilt * height) and divided by it again when it is counted;
/// a tilt of 0 stores the plain chance.
struct Follower {
    u: f64,
    k: usize,
    score: usize,
    top: usize,
    tilt: f64,
    /// The lowest score at which an excursion goes on: 1, or 0 to try a wrong rule.
    lowest: usize,
}

impl Follower {
    fn index(&self, (w, run, seeded, reached): State) -> usize {
        ((w * (self.k + 1) + run) * 2 + seeded as usize) * 2 + reached as usize
    }

    fn state(&self, index: usize) -> State {
        let (rest, reached) = (index / 2, index % 2 == 1);
        let (rest, seeded) = (rest / 2, rest % 2 == 1);
        (rest / (self.k + 1), rest % (self.k + 1), seeded, reached)
    }

    fn step_up(&self, (w, run, seeded, reached): State) -> State {
        let run = (run + 1).min(self.k);
        (w + 1, run, seeded || run == self.k, reached || w + 1 >= self.score)
    }

    /// Add the chance `p` of arriving in `to`, counting events the first time they happen.
    fn arrive(&self, from: State, to: State, p: f64, next: &mut [f64], out: &mut Followed) {
        let stored = p * (self.tilt * (to.0 as f64 - from.0 as f64)).exp();
        // Counts are relative to the chance e^(-tilt * score), which cancels in their ratios.
        let p = stored * (self.tilt * (self.score as f64 - to.0 as f64)).exp();
        if to.3 && !from.3 {
            out.reached += p;
            out.seeded_on_arrival += if to.2 { p } else { 0.0 };
        }
        if to.2 && to.0 >= self.score {
            out.seeded += p;
        } else if to.0 > self.top {
            out.unresolved += p;
        } else {
            next[self.index(to)] += stored;
        }
    }

    fn run(&self) -> Followed {
        let mut out = Followed::default();
        let mut now = vec![0.0; self.index((self.top + 1, 0, false, false))];
        let mut next = now.clone();
        let start = (0, 0, false, false);
        self.arrive(start, self.step_up(start), self.u, &mut now, &mut out);
        while now.iter().sum::<f64>() > 1e-18 {
            next.fill(0.0);
            for (index, &p) in now.iter().enumerate().filter(|(_, p)| **p > 0.0) {
                let from = self.state(index);
                self.arrive(from, self.step_up(from), p * self.u, &mut next, &mut out);
                if from.0 >= 2 + self.lowest {
                    let down = (from.0 - 2, 0, from.2, from.3);
                    self.arrive(from, down, p * (1.0 - self.u), &mut next, &mut out);
                }
            }
            std::mem::swap(&mut now, &mut next);
        }
        out.unresolved += now.iter().sum::<f64>();
        out
    }
}

fn follow(u: f64, k: usize, score: usize) -> Followed {
    let above = (32.0 / karlin_altschul_lambda(u, 2.0)).ceil() as usize;
    Follower { u, k, score, top: score.max(k) + above, tilt: 0.0, lowest: 1 }.run()
}

/// The mean number of positions from one fresh start to the next: 1 for the first step,
/// plus, for each later position, the chance that the excursion is still going.
fn mean_positions_per_start(u: f64) -> f64 {
    let top = (45.0 / karlin_altschul_lambda(u, 2.0)).ceil() as usize;
    let mut now = vec![0.0; top + 3];
    now[1] = u;
    let mut mean = 1.0;
    loop {
        let going: f64 = now.iter().sum();
        if going < 1e-18 {
            return mean;
        }
        mean += going;
        let mut next = vec![0.0; top + 3];
        for w in 1..=top {
            next[w + 1] += u * now[w];
            next[w.saturating_sub(2)] += (1.0 - u) * now[w];
        }
        next[0] = 0.0;
        now = next;
    }
}

/// At u = 0.5 the equation u e^lambda + (1-u) e^(-2 lambda) = 1 has e^lambda equal to the
/// golden ratio, 1.6180, so lambda = 0.481212 and K = 0.163119.
#[test]
fn lambda_and_k_at_one_half() {
    let walk = ChanceWalk::new(0.5).unwrap();
    let golden = (1.0 + 5f64.sqrt()) / 2.0;
    assert_relative_eq!(walk.lambda(), golden.ln(), epsilon = 0.0, max_relative = 1e-14);
    assert_relative_eq!(walk.lambda(), 0.48121182505960347, epsilon = 0.0, max_relative = 1e-14);
    assert_relative_eq!(
        walk.k_unseeded(),
        0.16311896062463216,
        epsilon = 0.0,
        max_relative = 1e-13
    );
}

/// From nearly no matches to just under 2/3, lambda solves its equation and agrees with
/// the bisection in `search`, and K agrees with the formula in `evalue`.
#[test]
fn lambda_and_k_agree_with_the_code_search_uses() {
    for u in [1e-6, 0.05, 0.1, 0.25, 0.3, 0.45, 0.5, 0.55, 0.6, 0.65, 0.666] {
        let walk = ChanceWalk::new(u).unwrap();
        let lambda = walk.lambda();
        let one = u * lambda.exp() + (1.0 - u) * (-2.0 * lambda).exp();
        println!("u {u} lambda {lambda} K {}", walk.k_unseeded());
        assert_relative_eq!(one, 1.0, epsilon = 0.0, max_relative = 1e-14);
        assert_relative_eq!(
            lambda,
            karlin_altschul_lambda(u, 2.0),
            epsilon = 0.0,
            max_relative = 1e-10
        );
        let k = karlin_altschul_k_theory(u, 2.0).unwrap();
        assert_relative_eq!(walk.k_unseeded(), k, epsilon = 0.0, max_relative = 1e-9);
        let x = (-lambda).exp();
        let k_disc = (1.0 - u) * (1.0 - x.powi(3)) * (3.0 * u / x - 2.0);
        assert_relative_eq!(walk.k_unseeded(), k_disc, epsilon = 0.0, max_relative = 1e-9);
    }
}

/// K counted instead of derived. One excursion can start every `mean_positions_per_start`
/// positions, and each reaches S with `reach_probability`, so the regions per position
/// divided by e^(-lambda S) must approach K as S grows.
#[test]
fn k_matches_a_count_of_excursions_at_high_scores() {
    for (u, score) in [(0.1, 30), (0.3, 40), (0.5, 80), (0.55, 100), (0.6, 160)] {
        let walk = ChanceWalk::new(u).unwrap();
        let per_position = walk.reach_probability(score).unwrap() / mean_positions_per_start(u);
        let counted = per_position * (walk.lambda() * score as f64).exp();
        println!("u {u} counted {counted} formula {}", walk.k_unseeded());
        assert_relative_eq!(counted, walk.k_unseeded(), epsilon = 0.0, max_relative = 1e-10);
    }
}

/// Small scores by hand at u = 1/2. To reach 2: match, match (from 1 a mismatch ends it).
/// To reach 3: after two matches at 2, a mismatch gives 0, so again only matches, 1/8.
/// To reach 4: from 3 a mismatch gives 1, and two matches bring it back to 3, so the chance
/// from 3 is 1/2 + 1/2 * 1/4 of itself = 4/7, and the total is 1/8 * 4/7 = 1/14.
#[test]
fn reach_probability_by_hand() {
    let walk = ChanceWalk::new(0.5).unwrap();
    for (score, expected) in [(1, 0.5), (2, 0.25), (3, 0.125), (4, 1.0 / 14.0)] {
        let reach = walk.reach_probability(score).unwrap();
        assert_relative_eq!(reach, expected, epsilon = 0.0, max_relative = 1e-15);
    }
}

/// The 18 cases of panel c in `docs/chance_regions/chance_regions_ecoli.png`: k = 18 to 23
/// at u = 0.50 with score 30, 0.55 with 42 and 0.60 with 72.
/// Running each u as its own test lets them run at the same time.
#[rstest]
#[case(0.50, 30)]
#[case(0.55, 42)]
#[case(0.60, 72)]
fn seed_probability_matches_following_every_walk(#[case] u: f64, #[case] score: usize) {
    let walk = ChanceWalk::new(u).unwrap();
    for k in 18..=23 {
        let found = walk.seed_probability(k, score).unwrap();
        let followed = follow(u, k, score);
        println!("u {u} S {score} k {k} {found:?} {followed:?}");
        assert!(followed.unresolved < 1e-9 * followed.seeded);
        let expected = followed.seeded / followed.reached;
        assert_relative_eq!(found.low, expected, epsilon = 0.0, max_relative = 1e-8);
        assert!(found.high >= found.low && found.high - found.low <= 1e-9 * found.low);
        assert_relative_eq!(found.high, expected, epsilon = 0.0, max_relative = 1e-8);
        // Rounding leaves something: over 100 equations are never all met exactly.
        assert!(found.residual > 0.0 && found.residual < 1e-12, "{}", found.residual);
    }
}

/// `docs/chance_regions/simulation.md` says what changes when a region ends below 0 instead of
/// at 0 or below: hardly anything in the shares, but much in the chance of reaching S. All
/// walks are followed under the wrong rule, for the 18 cases above.
#[test]
fn ending_a_region_below_zero_changes_what_the_page_says() {
    let (mut shares, mut reached) = (Vec::new(), Vec::new());
    for (u, score) in [(0.50, 30), (0.55, 42), (0.60, 72)] {
        let walk = ChanceWalk::new(u).unwrap();
        let top = score + (32.0 / walk.lambda()).ceil() as usize;
        for k in 18..=23 {
            let wrong = Follower { u, k, score, top, tilt: 0.0, lowest: 0 }.run();
            assert!(wrong.unresolved < 1e-9 * wrong.seeded);
            let share = walk.seed_probability(k, score).unwrap().low;
            shares.push(100.0 * (wrong.seeded / wrong.reached / share - 1.0).abs());
            reached.push(100.0 * (wrong.reached / walk.reach_probability(score).unwrap() - 1.0));
        }
    }
    println!("shares {shares:?} reached {reached:?}");
    let most = |values: &[f64]| values.iter().copied().fold(f64::MIN, f64::max);
    let least = reached.iter().copied().fold(f64::MAX, f64::min);
    let page = format!("{}/docs/chance_regions/simulation.md", env!("CARGO_MANIFEST_DIR"));
    let page = std::fs::read_to_string(page).unwrap();
    let page = page.split_whitespace().collect::<Vec<_>>().join(" ");
    for text in [
        format!("changes the shares by about {:.2}% of their value at most", most(&shares)),
        format!("it would be {least:.0} to {:.0}% higher", most(&reached)),
    ] {
        assert!(page.contains(&text), "{text}");
    }
}

/// Short k, scores below k (the seed itself then passes the score) and few matches.
#[test]
fn seed_probability_matches_at_the_edges() {
    for (u, k, score) in [
        (0.5, 1, 20),
        (0.5, 2, 10),
        (0.5, 3, 4),
        (0.5, 4, 4),
        (0.5, 5, 6),
        (0.5, 10, 3),
        (0.6, 20, 1),
        (0.05, 4, 9),
        (0.1, 5, 12),
        (0.63, 12, 40),
    ] {
        let found = ChanceWalk::new(u).unwrap().seed_probability(k, score).unwrap();
        let followed = follow(u, k, score);
        println!("u {u} k {k} S {score} {found:?} {followed:?}");
        assert_relative_eq!(
            found.low,
            followed.seeded / followed.reached,
            epsilon = 0.0,
            max_relative = 1e-7
        );
    }
}

/// Every walk that reaches 1 has had one match, and every walk that reaches 4 opened with
/// three matches (a mismatch at 1 or 2 ends it), so k = 1 and k = 3 are always found.
#[test]
fn a_seed_no_walk_can_avoid_is_always_found() {
    let walk = ChanceWalk::new(0.5).unwrap();
    for (k, score) in [(1, 1), (1, 20), (3, 4), (3, 30)] {
        assert_relative_eq!(walk.seed_probability(k, score).unwrap().low, 1.0, epsilon = 1e-9);
    }
}

/// k = 5, S = 6: four matches, a mismatch, four matches reaches 6 with no run of five.
/// One more match completes the run at 7. A calculation that stops at the first arrival at
/// 6 misses that walk, so it finds too few seeds.
#[test]
fn a_seed_completed_after_the_score_is_reached_counts() {
    let followed = follow(0.5, 5, 6);
    let on_arrival = followed.seeded_on_arrival / followed.reached;
    let found = ChanceWalk::new(0.5).unwrap().seed_probability(5, 6).unwrap();
    println!("on arrival {on_arrival}, at any time {}", found.low);
    // 55/64 on arrival. Both values are what `follow` gives, written out so that a change in
    // either calculation shows.
    assert_relative_eq!(on_arrival, 0.859_375, epsilon = 0.0, max_relative = 1e-9);
    assert_relative_eq!(found.low, 0.930_677_525_815_73, epsilon = 0.0, max_relative = 1e-9);
    assert_relative_eq!(
        found.low,
        followed.seeded / followed.reached,
        epsilon = 0.0,
        max_relative = 1e-9
    );
}

/// u within 0.001 of 2/3, where a mismatch hardly makes the walk drift down. The walks are
/// followed up to a score of 150 only: one that gets there has had its run of k.
#[test]
fn seed_probability_matches_following_walks_next_to_two_thirds() {
    for (u, k, score) in [(0.666, 8, 10), (0.666, 6, 5), (0.6665, 8, 8)] {
        let found = ChanceWalk::new(u).unwrap().seed_probability(k, score).unwrap();
        let followed = Follower { u, k, score, top: 150, tilt: 0.0, lowest: 1 }.run();
        println!("u {u} k {k} S {score} {found:?} {followed:?}");
        assert!(followed.unresolved < 1e-9 * followed.seeded);
        let expected = followed.seeded / followed.reached;
        assert_relative_eq!(found.low, expected, epsilon = 0.0, max_relative = 1e-9);
    }
}

/// A score of 190 at u = 0.1, which about 1 walk in 10^189 reaches. 60 matches in a row are
/// then not certain: 98.7% of those walks have them.
#[test]
fn seed_probability_matches_following_walks_to_a_rare_score() {
    let (u, k, score) = (0.1, 60, 190);
    let tilt = karlin_altschul_lambda(u, 2.0);
    let found = ChanceWalk::new(u).unwrap().seed_probability(k, score).unwrap();
    let followed = Follower { u, k, score, top: score + 20, tilt, lowest: 1 }.run();
    println!("{found:?} {followed:?}");
    assert!(followed.unresolved < 1e-9 * followed.seeded);
    let expected = followed.seeded / followed.reached;
    assert!(expected < 0.99, "{expected}");
    assert_relative_eq!(found.low, expected, epsilon = 0.0, max_relative = 1e-9);
}

/// For k = 200 the first highest score tried, 28 / lambda + k above the seed, leaves the two
/// bounds 1 part in 1000 apart. The answer must come from a higher one.
#[test]
fn bounds_that_are_too_far_apart_are_narrowed() {
    let (k, walk) = (200, ChanceWalk::new(0.6).unwrap());
    let first = k + (28.0 / walk.lambda()).ceil() as usize + k;
    let found = walk.seed_probability(k, 20).unwrap();
    println!("first {first} {found:?}");
    assert!(found.highest_score > first);
    assert!(found.high >= found.low && found.high - found.low <= 1e-9 * found.low);
}

/// For small u nearly every step is a mismatch. The chance of reaching 2 is u^2 (two matches
/// at once), a new best before a drop of 9 comes almost only from an immediate match, and a
/// walk that reaches 4 has opened with 3 matches.
#[test]
fn small_match_probabilities_keep_their_digits() {
    for u in [1e-17, 1e-12, 1e-8] {
        let walk = ChanceWalk::new(u).unwrap();
        let k = karlin_altschul_k_theory(u, 2.0).unwrap();
        println!("u {u} K {} {k} {:?}", walk.k_unseeded(), walk.seed_probability(3, 4));
        assert_relative_eq!(walk.k_unseeded(), k, epsilon = 0.0, max_relative = 1e-12);
        let reach = walk.reach_probability(2).unwrap();
        assert_relative_eq!(reach, u * u, epsilon = 0.0, max_relative = 1e-14);
        let with_drop = walk.lambda_with_drop(9).unwrap();
        assert_relative_eq!(with_drop, -u.ln(), epsilon = 0.0, max_relative = 1e-8);
        let seeded = walk.seed_probability(3, 4).unwrap();
        assert_relative_eq!(seeded.low, 1.0, epsilon = 0.0, max_relative = 1e-12);
        assert_relative_eq!(seeded.high, 1.0, epsilon = 0.0, max_relative = 1e-12);
    }
}

/// Close to u = 2/3 the average score falls by d = 2 - 3u per position with a variance of
/// 9 u (1-u) = 2, and lambda is 2d / 2 = d up to terms of order d^2. K, lambda times the
/// average rise of the walk weighted by e^(lambda S), is then d * d.
#[test]
fn lambda_and_k_keep_their_digits_next_to_two_thirds() {
    for below in [1e-8, 1e-10, 1e-12, 1e-14] {
        let u = 2.0 / 3.0 - below;
        let drift = (-3.0f64).mul_add(u, 2.0);
        let walk = ChanceWalk::new(u).unwrap();
        println!("drift {drift:e} lambda {:e} K {:e}", walk.lambda(), walk.k_unseeded());
        assert_relative_eq!(walk.lambda(), drift, epsilon = 0.0, max_relative = 1e-7);
        assert_relative_eq!(walk.k_unseeded(), drift * drift, epsilon = 0.0, max_relative = 1e-7);
    }
}

/// The chance of reaching S has a closed form too. e^(lambda w), 1 and z^w all solve
/// v(w) = u v(w+1) + (1-u) v(w-2), with z = -(1-u) e^(-lambda) / u. The mix that is 0 at
/// w = 0 and w = -1 is v(w) = e^(lambda w) - 1 + c (z^w - 1), and the chance is u v(1) / v(S).
#[test]
fn reach_probability_matches_its_closed_form_for_long_climbs() {
    for (u, score) in [(0.5, 30), (0.6, 2_000), (0.666, 72), (0.6666, 100_000)] {
        let walk = ChanceWalk::new(u).unwrap();
        let lambda = walk.lambda();
        let z = -(1.0 - u) * (-lambda).exp() / u;
        let c = -(-lambda).exp_m1() / (1.0 / z - 1.0);
        let v = |w: f64| (lambda * w).exp_m1() + c * (z.powf(w) - 1.0);
        let reach = walk.reach_probability(score).unwrap();
        println!("u {u} S {score} {reach:e}");
        assert_relative_eq!(
            reach,
            u * v(1.0) / v(score as f64),
            epsilon = 0.0,
            max_relative = 1e-10
        );
    }
}

/// One side of an extension at u = 1/2. A drop of 1 or 2 leaves no room for a mismatch, so
/// the next match must come at once: 1/2. A drop of 3 is the 4/7 worked out above.
#[test]
fn new_best_probability_by_hand() {
    let walk = ChanceWalk::new(0.5).unwrap();
    for (drop, expected) in [(1, 0.5), (2, 0.5), (3, 4.0 / 7.0)] {
        let next = walk.new_best_probability(drop).unwrap();
        assert_relative_eq!(next, expected, epsilon = 0.0, max_relative = 1e-15);
        assert_relative_eq!(walk.lambda_with_drop(drop).unwrap(), -expected.ln());
    }
}

/// The chance of a new best score, followed step by step: the walk starts at its best, a
/// new best is one above it, and the stop is `drop` below it.
fn follow_to_new_best(u: f64, drop: usize) -> f64 {
    let mut now = vec![0.0; drop + 1];
    now[0] = 1.0;
    let mut new_best = 0.0;
    while now.iter().sum::<f64>() > 1e-18 {
        let mut next = vec![0.0; drop + 1];
        for (below, p) in now.iter().enumerate() {
            match below {
                0 => new_best += u * p,
                _ => next[below - 1] += u * p,
            }
            if below + 2 < drop {
                next[below + 2] += (1.0 - u) * p;
            }
        }
        now = next;
    }
    new_best
}

/// Search gives up at a drop of 9, not 8: it stops when the drop is more than 8.0.
#[test]
fn lambda_with_drop_matches_following_one_side() {
    assert_eq!(stopping_drop(DEFAULT_XDROP), Ok(9));
    assert_eq!(stopping_drop(7.5), Ok(8));
    // Within the search's allowance for rounding of 8, so the same as 8.
    assert_eq!(stopping_drop(7.9999995), Ok(9));
    for u in [0.1, 0.50, 0.55, 0.60, 0.65] {
        let walk = ChanceWalk::new(u).unwrap();
        for drop in [1, 2, 3, 8, 9, 30] {
            let followed = -follow_to_new_best(u, drop).ln();
            println!("u {u} drop {drop} {followed} lambda {}", walk.lambda());
            let lambda = walk.lambda_with_drop(drop).unwrap();
            assert_relative_eq!(lambda, followed, epsilon = 0.0, max_relative = 1e-12);
            assert!(lambda >= walk.lambda() * (1.0 - 1e-12));
        }
    }
}

#[test]
fn unsupported_input_is_an_error() {
    for u in [0.0, -0.1, 2.0 / 3.0, 0.905, 1.0, f64::INFINITY] {
        assert_eq!(ChanceWalk::new(u), Err(ChanceError::MatchProbability(u)));
    }
    assert!(ChanceWalk::new(f64::NAN).is_err());
    let walk = ChanceWalk::new(0.5).unwrap();
    assert_eq!(walk.reach_probability(0), Err(ChanceError::Zero("score")));
    assert_eq!(walk.seed_probability(0, 9), Err(ChanceError::Zero("k-mer size")));
    assert_eq!(walk.lambda_with_drop(0), Err(ChanceError::Zero("drop")));
    assert_eq!(walk.new_best_probability(0), Err(ChanceError::Zero("drop")));
    assert!(matches!(walk.score_for_bits(f64::NAN), Err(ChanceError::Bits(_))));
    assert!(matches!(stopping_drop(f64::NAN), Err(ChanceError::Margin(_))));
    assert_eq!(walk.reach_probability(2000), Err(ChanceError::ScoreTooHigh(2000)));
    assert_eq!(walk.seed_probability(1100, 9), Err(ChanceError::SeedTooRare(1100)));
    assert_eq!(walk.reach_probability(usize::MAX), Err(ChanceError::TooLarge("score")));
    assert_eq!(walk.lambda_with_drop(usize::MAX), Err(ChanceError::TooLarge("drop")));
    for margin in [f64::INFINITY, -1.0] {
        assert_eq!(stopping_drop(margin), Err(ChanceError::Margin(margin)));
    }
    // The largest margin accepted gives the largest drop accepted.
    assert_eq!(stopping_drop(99_999.5), Ok(100_000));
    // Within the allowance for rounding of 100,000, which would give a drop above the largest.
    assert_eq!(stopping_drop(99_999.999_999_5), Err(ChanceError::Margin(99_999.999_999_5)));
    assert!(walk.lambda_with_drop(100_000).is_ok());
    assert_eq!(stopping_drop(100_000.0), Err(ChanceError::Margin(100_000.0)));
    // Equations for scores up to 100,000 with 412 numbers each are above the memory limit.
    let almost = ChanceWalk::new(0.6666).unwrap();
    assert_eq!(
        almost.seed_probability(400, 100_000),
        Err(ChanceError::NotConverged { k: 400, score: 100_000 })
    );
    // Here equations are solved, up to the largest system, and the bounds still disagree.
    assert_eq!(
        ChanceWalk::new(0.66666).unwrap().seed_probability(60, 30),
        Err(ChanceError::NotConverged { k: 60, score: 30 })
    );
}

/// At u = 1/2 and 30 bits: (30 ln 2 + ln 0.163119) / 0.481212 = (20.794 - 1.813) / 0.481212
/// = 39.4, so the score must be 40. In 60 positions, 54 matches and 6 mismatches score 42, and
/// 53 and 7 score 39.
#[test]
fn score_and_mismatches_for_thirty_bits_by_hand() {
    let walk = ChanceWalk::new(0.5).unwrap();
    assert_eq!(walk.score_for_bits(30.0), Ok(40));
    // 18 bits: (12.477 - 1.813) / 0.481212 = 22.2.
    assert_eq!(walk.score_for_bits(18.0), Ok(23));
    assert_eq!(mismatches_allowed(60, 40), Some(6));
    assert_eq!(mismatches_allowed(40, 40), Some(0));
    assert_eq!(mismatches_allowed(39, 40), None);
    for bits in [0.0, -1.0, f64::INFINITY] {
        assert_eq!(walk.score_for_bits(bits), Err(ChanceError::Bits(bits)));
    }
    assert_eq!(walk.score_for_bits(80_000.0), Err(ChanceError::BitsTooHigh(80_000.0)));
    let almost = ChanceWalk::new(0.666_66).unwrap();
    assert_eq!(almost.score_for_bits(30.0), Err(ChanceError::ScoreTooLow(1)));
}

/// The bits agree with the E-value code search uses, and trying every score and every number
/// of mismatches finds the same limits.
#[test]
fn score_and_mismatches_match_trying_every_one() {
    for u in ALPHABET_U.into_iter().chain([0.6]) {
        let walk = ChanceWalk::new(u).unwrap();
        let k = karlin_altschul_k_theory(u, 2.0).unwrap();
        let expected = (walk.lambda() * 40.0 - k.ln()) / 2f64.ln();
        assert_relative_eq!(walk.bits(40), expected, epsilon = 0.0, max_relative = 1e-9);
        for bits in 10..=40 {
            let bits = f64::from(bits);
            let score = walk.score_for_bits(bits).unwrap();
            assert_eq!(Some(score), (1..500).find(|&s| walk.bits(s) >= bits), "u {u} bits {bits}");
            for length in 1..=120usize {
                let tried = (0..=length).rev().find(|x| length - x >= 2 * x + score);
                assert_eq!(mismatches_allowed(length, score), tried, "length {length}");
            }
        }
    }
}

/// The bits formula is refused while lambda times the score is below 1. At u = 0.65,
/// lambda = 0.04961: score 20 gives 0.992 and score 21 gives 1.042.
#[test]
fn bits_of_a_score_that_is_not_yet_high_are_refused() {
    let walk = ChanceWalk::new(0.65).unwrap();
    assert_eq!(walk.score_for_bits(walk.bits(20)), Err(ChanceError::ScoreTooLow(20)));
    assert_eq!(walk.score_for_bits(walk.bits(21)), Ok(21));
}

/// Asking for exactly the bits of a score gives that score back, also where the division
/// rounds to just above or below a whole number.
#[test]
fn score_for_bits_undoes_bits() {
    for u in ALPHABET_U.into_iter().chain([0.6]) {
        let walk = ChanceWalk::new(u).unwrap();
        for score in (10..=400).chain(99_000..=99_050) {
            let bits = walk.bits(score);
            assert_eq!(walk.score_for_bits(bits), Ok(score), "u {u}");
            // The next larger number takes one more point.
            let more = f64::from_bits(bits.to_bits() + 1);
            assert_eq!(walk.score_for_bits(more), Ok(score + 1), "u {u}");
        }
    }
}

/// Counting excursions at the low scores of the short-region figure gives the same bits as
/// the formula, to within 0.05 bits, over the range of u of the 23 supported alphabets.
#[test]
fn bits_of_short_regions_match_a_count_of_excursions() {
    let mut largest: f64 = 0.0;
    for u in ALPHABET_U {
        let walk = ChanceWalk::new(u).unwrap();
        let positions = mean_positions_per_start(u);
        for bits in 10..=40 {
            let score = walk.score_for_bits(f64::from(bits)).unwrap();
            let counted = -(walk.reach_probability(score).unwrap() / positions).log2();
            largest = largest.max((counted - walk.bits(score)).abs());
        }
    }
    println!("largest difference {largest} bits");
    assert!(largest < 0.05, "{largest}");
}

/// Numbers in 0..1 that are the same on every run (the SplitMix64 generator).
struct Draws(u64);

impl Draws {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Matches and mismatches of one excursion that reaches `score`. `reach[w]` is the chance of
/// reaching the score from w, by which each step up is made more likely until it is reached.
/// `chance_simulation` draws such walks without any formula and keeps only counts. `found` needs
/// every position.
fn draw_excursion(u: f64, score: usize, reach: &[f64], draws: &mut Draws) -> Vec<bool> {
    let (mut w, mut reached, mut steps) = (1, score == 1, vec![true]);
    while w > 0 {
        let up = if reached { u } else { u * reach[w + 1] / reach[w] };
        let matched = draws.next() < up;
        w = if matched { w + 1 } else { w.saturating_sub(2) };
        reached |= w >= score;
        steps.push(matched);
    }
    steps
}

/// How many positions one side of an extension keeps: up to its best score, stopping once the
/// score is more than `margin` below it.
fn kept(side: impl Iterator<Item = bool>, margin: i64) -> usize {
    let (mut now, mut best, mut length) = (0, 0, 0);
    for (i, matched) in side.enumerate() {
        now += if matched { 1 } else { -2 };
        if now > best {
            (best, length) = (now, i + 1);
        } else if best - now > margin {
            break;
        }
    }
    length
}

/// Whether extending the runs of `k` or more both ways, and joining regions that touch,
/// leaves a region that scores `score` or more.
fn found(steps: &[bool], k: usize, score: i64, margin: i64) -> bool {
    let mut regions: Vec<(usize, usize)> = Vec::new();
    let mut start = 0;
    for run in steps.chunk_by(|a, b| a == b) {
        let end = start + run.len();
        if run[0] && run.len() >= k {
            let from = start - kept(steps[..start].iter().rev().copied(), margin);
            let to = end + kept(steps[end..].iter().copied(), margin);
            match regions.last_mut() {
                Some(last) if from <= last.1 => last.1 = last.1.max(to),
                _ => regions.push((from, to)),
            }
        }
        start = end;
    }
    let points = |&(from, to): &(usize, usize)| -> i64 {
        steps[from..to].iter().map(|&matched| if matched { 1 } else { -2 }).sum()
    };
    regions.iter().any(|region| points(region) >= score)
}

/// The share of `drawn` excursions that reach `score` in which an extension with the search's
/// default give-up margin finds a region of that score, from a seed of `k`.
fn share_found(u: f64, k: usize, score: usize, drawn: usize) -> f64 {
    let walk = ChanceWalk::new(u).unwrap();
    let to_score = walk.reach_probability(score).unwrap();
    // Reaching the score passes every height w, so Pr(score from w) = Pr(score) / Pr(w).
    let reach: Vec<f64> = (0..=score)
        .map(|w| if w == 0 { 0.0 } else { to_score / walk.reach_probability(w).unwrap() })
        .collect();
    let mut draws = Draws(1);
    let margin = DEFAULT_XDROP as i64;
    let count = (0..drawn)
        .filter(|_| found(&draw_excursion(u, score, &reach, &mut draws), k, score as i64, margin))
        .count();
    count as f64 / drawn as f64
}

/// Prints the shares in `docs/chance_regions/README.md`. Too slow for every test run.
#[test]
#[ignore = "draws 1.2 million walks; its command is in docs/chance_regions/README.md"]
fn shares_found_with_the_give_up_margin() {
    for (u, score) in [(0.50, 30), (0.55, 42), (0.60, 72)] {
        println!("u {u} score {score}: {:.2}% found", 100.0 * share_found(u, 18, score, 400_000));
    }
}

/// The columns of a table in `docs/chance_regions/`, without its header.
fn published(name: &str) -> Vec<Vec<f64>> {
    let path = format!("{}/docs/chance_regions/{name}", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(path).unwrap();
    text.lines()
        .skip(1)
        .map(|line| line.split('\t').map(|entry| entry.parse().unwrap()).collect())
        .collect()
}

/// The tables behind the figures hold what the module computes, so a change here cannot leave
/// them out of date. They have 12 decimals.
#[test]
fn the_published_tables_match_the_module() {
    let near = |a: f64, b: f64| assert!((a - b).abs() < 1e-11, "table {a}, module {b}");
    let lambdas = published("lambda_and_k.tsv");
    assert_eq!(lambdas.len(), 133);
    for row in lambdas {
        let walk = ChanceWalk::new(row[0]).unwrap();
        near(row[1], walk.lambda());
        near(row[2], walk.k_unseeded());
    }
    let seeds = published("seed_probability.tsv");
    assert_eq!(seeds.len(), 18);
    for row in seeds {
        let walk = ChanceWalk::new(row[0]).unwrap();
        let p = walk.seed_probability(row[2] as usize, row[1] as usize).unwrap();
        near(row[3], p.low);
        near(row[4], p.high);
    }
    let drops = published("lambda_with_drop.tsv");
    assert_eq!(drops.len(), 90);
    for row in drops {
        let walk = ChanceWalk::new(row[0]).unwrap();
        near(row[2], walk.lambda());
        near(row[3], walk.lambda_with_drop(row[1] as usize).unwrap());
    }
    let margin = published("give_up_margin.tsv");
    assert_eq!(margin, [[DEFAULT_XDROP, stopping_drop(DEFAULT_XDROP).unwrap() as f64]]);
}

/// The seed probability is an upper limit on what search finds, because the give-up margin
/// cuts some regions short. The shares found at a margin of 8 are those in
/// `docs/chance_regions/README.md`, which `shares_found_with_the_give_up_margin` prints. The
/// tolerance is 4 standard errors of the 20,000 drawn here.
#[rstest]
#[case(0.50, 30, 0.174)]
#[case(0.55, 42, 0.148)]
#[case(0.60, 72, 0.047)]
fn the_give_up_margin_loses_regions(#[case] u: f64, #[case] score: usize, #[case] share: f64) {
    let (k, drawn) = (18, 20_000);
    let here = share_found(u, k, score, drawn);
    let limit = ChanceWalk::new(u).unwrap().seed_probability(k, score).unwrap().low;
    println!("u {u}: {here} found, seed probability {limit}");
    assert!((here - share).abs() < 4.0 * (share * (1.0 - share) / drawn as f64).sqrt());
    assert!(here < limit);
}
