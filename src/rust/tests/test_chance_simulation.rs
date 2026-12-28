//! Checks the walks of `chance_simulation` against a slow version that writes every score
//! down first and then looks the answer up, and the counts against `chance_regions`.

use approx::assert_relative_eq;
use rstest::rstest;

use crate::chance_regions::ChanceWalk;
use crate::chance_simulation::{
    follow_excursion, one_side, raised_match_chance, random_stream, Excursions, Held, SideCounts,
    Until,
};

/// The scores after each position. Past the end of `matches` every position is a mismatch,
/// which adds no seed and no new best score, so every walk ends.
fn scores(matches: &[bool]) -> Vec<i64> {
    let steps = matches.iter().copied().chain(std::iter::repeat(false));
    let sums = steps.scan(0, |now, matched| {
        *now += if matched { 1 } else { -2 };
        Some(*now)
    });
    sums.take(3 * matches.len() + 10).collect()
}

/// The definition, word for word: the excursion ends where the score is first 0 or below. It
/// holds a seed when some k positions in a row all match and the score is S or above at the
/// last of them or later in the excursion.
fn look_up_excursion(k: usize, score: i64, matches: &[bool]) -> Option<Held> {
    let all = scores(matches);
    let end = all.iter().position(|&now| now <= 0).unwrap();
    let excursion = &all[..end];
    let arrival = excursion.iter().position(|&now| now >= score)?;
    let completed: Vec<usize> = (0..end)
        .filter(|&last| last + 1 >= k)
        .filter(|&last| (last + 1 - k..=last).all(|i| matches.get(i) == Some(&true)))
        .collect();
    Some(Held {
        seed: completed.iter().any(|&last| excursion[last..].iter().any(|&now| now >= score)),
        seed_on_arrival: completed.iter().any(|&last| last <= arrival),
    })
}

/// The best score up to the first position that is `drop` or more below the best so far.
fn look_up_one_side(drop: i64, matches: &[bool]) -> u64 {
    let all = scores(matches);
    let best = |i: usize| all[..=i].iter().copied().max().unwrap().max(0);
    let stop = (0..all.len()).find(|&i| best(i) - all[i] >= drop).unwrap();
    best(stop) as u64
}

/// Every way to order matches and mismatches over 16 positions.
fn all_short_sequences() -> impl Iterator<Item = Vec<bool>> {
    (0u32..1 << 16).map(|bits| (0..16).map(|i| bits >> i & 1 == 1).collect())
}

/// The fast walk and the written-out one agree on all 65,536 sequences of 16 positions. The
/// cases include a score below k, where the seed itself passes the score.
#[rstest]
#[case(1, 1)]
#[case(3, 4)]
#[case(5, 6)]
#[case(6, 3)]
#[case(4, 8)]
fn the_fast_excursion_matches_the_written_out_one(#[case] k: usize, #[case] score: i64) {
    let mut kinds = std::collections::BTreeMap::new();
    for matches in all_short_sequences() {
        let mut next = matches.iter().copied().chain(std::iter::repeat(false));
        let fast = follow_excursion(k, score, |_| next.next().unwrap());
        assert_eq!(fast, look_up_excursion(k, score, &matches), "k {k} S {score} {matches:?}");
        let kind = fast.map(|held| (held.seed, held.seed_on_arrival));
        *kinds.entry(kind).or_insert(0) += 1;
    }
    println!("k {k} S {score} {kinds:?}");
    let seeds_on_arrival = kinds.contains_key(&Some((true, true)));
    // A run of k needs k points, so with S below k no seed is complete on arrival.
    assert_eq!(seeds_on_arrival, score >= k as i64);
    assert!(kinds.contains_key(&None) && kinds.keys().any(|kind| kind.is_some_and(|(s, _)| s)));
}

/// k = 5, S = 6: four matches, a mismatch and four matches reach 6 without five in a row, and
/// one more match completes the five at 7. This is panel a of
/// `docs/chance_regions/chance_regions_ecoli.png`.
#[test]
fn a_seed_completed_after_arrival_is_told_apart() {
    let matches = [true, true, true, true, false, true, true, true, true, true];
    let follow = |n: usize| {
        let mut next = matches[..n].iter().copied().chain(std::iter::repeat(false));
        follow_excursion(5, 6, |_| next.next().unwrap())
    };
    assert_eq!(follow(8), None);
    assert_eq!(follow(9), Some(Held { seed: false, seed_on_arrival: false }));
    assert_eq!(follow(10), Some(Held { seed: true, seed_on_arrival: false }));
}

/// Search stops at a drop of 9 and not at 8, so both are here with small ones.
#[rstest]
fn the_fast_side_matches_the_written_out_one(#[values(1, 2, 3, 8, 9)] drop: i64) {
    for matches in all_short_sequences() {
        let mut next = matches.iter().copied().chain(std::iter::repeat(false));
        let fast = one_side(drop, || next.next().unwrap());
        assert_eq!(fast, look_up_one_side(drop, &matches), "drop {drop} {matches:?}");
    }
}

/// At u = 1/2 e^lambda is the golden ratio, so the raised chance is half of it, 0.809. For
/// every u the raised chance of a match and the matching one of a mismatch add up to 1.
#[test]
fn the_raised_match_chance_solves_its_equation() {
    let golden = (1.0 + 5f64.sqrt()) / 2.0;
    assert_relative_eq!(raised_match_chance(0.5).unwrap(), golden / 2.0, max_relative = 1e-14);
    for u in [0.01, 0.1, 0.5, 0.55, 0.6, 0.66] {
        let raised = raised_match_chance(u).unwrap();
        let mismatch = (1.0 - u) * (u / raised).powi(2);
        assert!(raised > u, "u {u} raised {raised}");
        assert_relative_eq!(raised + mismatch, 1.0, max_relative = 1e-12);
    }
}

#[test]
fn a_match_chance_without_lambda_has_no_raised_one() {
    for u in [0.0, -0.1, 2.0 / 3.0, 0.9, f64::NAN] {
        assert_eq!(raised_match_chance(u), None, "{u}");
    }
}

/// Score 6 is reached often enough to draw with the true match chance. Raising it until the
/// score is reached must leave both shares unchanged. No formula is involved.
#[test]
fn raising_the_match_chance_does_not_change_the_shares() {
    let excursions = Excursions { u: 0.5, k: 5, score: 6 };
    let n = 200_000;
    let plain = excursions.draw_with(0.5, Until::Reached(n), &mut random_stream(3, 0));
    let raised = excursions.draw(Until::Reached(n), &mut random_stream(3, 1));
    println!("plain {plain:?} raised {raised:?}");
    assert!(raised.drawn * 5 < plain.drawn);
    for (a, b) in
        [(plain.seeded, raised.seeded), (plain.seeded_on_arrival, raised.seeded_on_arrival)]
    {
        let (a, b) = (a as f64 / n as f64, b as f64 / n as f64);
        let error = ((a * (1.0 - a) + b * (1.0 - b)) / n as f64).sqrt();
        assert!((a - b).abs() < 4.0 * error, "{a} {b} standard error {error}");
    }
}

/// The same stream gives the same counts and another stream gives others.
#[test]
fn streams_are_reproducible_and_differ() {
    let excursions = Excursions { u: 0.5, k: 18, score: 30 };
    let draw = |stream| excursions.draw(Until::Drawn(2_000), &mut random_stream(3, stream));
    assert_eq!(draw(7), draw(7));
    assert_ne!(draw(7), draw(8));
    assert_eq!(draw(7).plus(draw(8)).drawn, 4_000);
}

/// Gains of 0, 1 and 3: the mean is 4/3 and q = 4 / (4 + 3). The variance is 7/3, so the
/// standard error is sqrt(7/9) / (4/3 * 7/3) = 0.28347.
#[test]
fn lambda_and_its_error_by_hand() {
    let counts = SideCounts { sides: 3, gained: 4, gained_squared: 10 };
    assert_relative_eq!(counts.lambda(), -(4f64 / 7.0).ln(), max_relative = 1e-14);
    assert_relative_eq!(counts.lambda_error(), 0.283_473_354_756_9, max_relative = 1e-10);
}

/// A small version of the run in `docs/chance_regions/simulation.md`, for every test run.
#[test]
fn a_small_simulation_agrees_with_the_formulas() {
    let walk = ChanceWalk::new(0.5).unwrap();
    let share = walk.seed_probability(18, 30).unwrap().low;
    let excursions = Excursions { u: 0.5, k: 18, score: 30 };
    let counts = excursions.draw(Until::Reached(20_000), &mut random_stream(3, 20));
    let counted = counts.seeded as f64 / 20_000.0;
    println!("{counts:?} formula {share}");
    assert!((counted - share).abs() < 4.0 * (share * (1.0 - share) / 20_000.0).sqrt());

    let sides = SideCounts::draw(0.5, 9, 50_000, &mut random_stream(3, 21));
    let lambda = walk.lambda_with_drop(9).unwrap();
    println!("{} +- {} formula {lambda}", sides.lambda(), sides.lambda_error());
    assert!((sides.lambda() - lambda).abs() < 4.0 * sides.lambda_error());
}

/// The columns of a table in `docs/chance_regions/`, without its header.
fn published(name: &str) -> Vec<Vec<f64>> {
    let path = format!("{}/docs/chance_regions/{name}", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(path).unwrap();
    let rows = text.lines().skip(1);
    rows.map(|line| line.split('\t').map(|entry| entry.parse().unwrap()).collect()).collect()
}

/// The predicted columns of the published tables hold what the formulas give now, and the
/// verdict in `docs/chance_regions/simulation.md` follows from the values beside them. The
/// standard errors of lambda are taken from the table.
///
/// The share of walks that were kept has a prediction too: the chance of reaching S times
/// e^(lambda S), the factor by which paths to S are drawn too often.
/// 34.81 and 16.81 are the 1% points of chi-square with 18 and 6 degrees of freedom.
#[test]
fn the_published_simulation_agrees_with_the_formulas() {
    let near = |a: f64, b: f64| assert!((a - b).abs() < 1e-6, "table {a}, formula {b}");
    let seeds = published("simulated_seed_probability.tsv");
    assert_eq!(seeds.len(), 18);
    let (mut sum, mut sum_on_arrival, mut sum_kept) = (0.0, 0.0, 0.0);
    for row in seeds {
        let walk = ChanceWalk::new(row[0]).unwrap();
        let share = walk.seed_probability(row[2] as usize, row[1] as usize).unwrap().low;
        near(row[9], share);
        near(row[7], row[5] / row[4]);
        let variance = share * (1.0 - share) / row[4];
        sum += (row[5] / row[4] - share).powi(2) / variance;
        sum_on_arrival += (row[6] / row[4] - share).powi(2) / variance;
        let reach = walk.reach_probability(row[1] as usize).unwrap();
        let kept = reach * (walk.lambda() * row[1]).exp();
        let kept_variance = kept * kept * (1.0 - kept) / row[4];
        sum_kept += (row[4] / row[3] - kept).powi(2) / kept_variance;
    }
    println!("seeds {sum}, seeds on arrival {sum_on_arrival}, kept {sum_kept}");
    assert!(sum_kept < 34.81);
    assert!(sum < 34.81);
    assert!(sum_on_arrival > 34.81);
    let sides = published("simulated_lambda_with_drop.tsv");
    assert_eq!(sides.len(), 6);
    let mut sum = 0.0;
    for row in sides {
        let lambda = ChanceWalk::new(row[0]).unwrap().lambda_with_drop(row[1] as usize).unwrap();
        near(row[7], lambda);
        near(row[5], (1.0 + 1.0 / row[3]).ln());
        sum += ((row[5] - lambda) / row[6]).powi(2);
    }
    println!("sides {sum}");
    assert!(sum < 16.81);
}
