//! Checks the walks of `chance_simulation` against a slow version that writes every score
//! down first and then looks the answer up, and the counts against `chance_regions`.

use approx::assert_relative_eq;
use rstest::rstest;
use statrs::distribution::{ChiSquared, ContinuousCDF};

use super::test_chance_regions::published;
use crate::chance_regions::ChanceWalk;
use crate::chance_simulation::{
    follow_excursion, one_side, raised_match_chance, random_stream, Excursions, Held, SeedCounts,
    SideCounts, Until,
};

/// How far a count may be from what is expected. The random numbers are the same in every run,
/// so a test passes or fails for good. Chance alone goes past 4 about once in 16,000 counts.
const MOST_STANDARD_ERRORS: f64 = 4.0;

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

/// A run of five completed below S after S was reached counts only if the score is at S again
/// later. 16 positions are too few for that, so these sequences (1 is a match) are longer.
/// In the first two the run ends one point below S and the region ends without another. In the
/// third the run ends at 7, one below, and the score climbs back to 8 without a new run of five:
///
/// ```text
/// match  1 1 1 1 0 1 1 1 1 0 1 1 1 1 0 0 0 1 1 1 1 1 0 1 1 1
/// score  1 2 3 4 2 3 4 5 6 4 5 6 7 8 6 4 2 3 4 5 6 7 5 6 7 8
///                                  ^ S reached     ^ run    ^ at S again: the seed counts
/// ```
///
/// The second is the same walk without the last four positions, so its seed does not count.
#[rstest]
#[case(7, "111101111011100011111", false)]
#[case(8, "1111011110111100011111", false)]
#[case(8, "11110111101111000111110111", true)]
fn a_seed_completed_below_the_score_counts_only_if_it_is_reached_again(
    #[case] score: i64,
    #[case] walk: &str,
    #[case] seed: bool,
) {
    let matches: Vec<bool> = walk.chars().map(|position| position == '1').collect();
    let mut next = matches.iter().copied().chain(std::iter::repeat(false));
    let expected = Some(Held { seed, seed_on_arrival: false });
    assert_eq!(follow_excursion(5, score, |_| next.next().unwrap()), expected);
    assert_eq!(look_up_excursion(5, score, &matches), expected);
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
    for u in [0.0, -0.1, 2.0 / 3.0, 0.9, 1e-308, f64::NAN] {
        assert_eq!(raised_match_chance(u), None, "{u}");
    }
}

/// Score 6 is reached often enough to draw with the true match chance. Raising it until the
/// score is reached must leave both shares unchanged. No formula is involved in the shares.
/// Raising makes a path to score 6 more frequent by e^(6 lambda), and e^lambda is the golden
/// ratio at u = 1/2, so 17.94 times fewer walks are needed.
#[test]
fn raising_the_match_chance_does_not_change_the_shares() {
    let excursions = Excursions { u: 0.5, k: 5, score: 6 };
    let n = 50_000;
    let plain = excursions.draw_with(0.5, Until::Reached(n), &mut random_stream(3, 0));
    let raised = excursions.draw(Until::Reached(n), &mut random_stream(3, 1));
    println!("plain {plain:?} raised {raised:?}");
    let fewer = plain.drawn as f64 / raised.drawn as f64;
    let golden = (1.0 + 5f64.sqrt()) / 2.0;
    assert_relative_eq!(fewer, golden.powi(6), max_relative = 0.03);
    for (a, b) in
        [(plain.seeded, raised.seeded), (plain.seeded_on_arrival, raised.seeded_on_arrival)]
    {
        let (a, b) = (a as f64 / n as f64, b as f64 / n as f64);
        let error = ((a * (1.0 - a) + b * (1.0 - b)) / n as f64).sqrt();
        assert!((a - b).abs() < MOST_STANDARD_ERRORS * error, "{a} {b} standard error {error}");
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

/// Every field has its own number, so a field that is left out or mixed up shows.
#[test]
fn pieces_add_up_in_every_field() {
    let count = |drawn, reached, seeded, seeded_on_arrival| SeedCounts {
        drawn,
        reached,
        seeded,
        seeded_on_arrival,
    };
    assert_eq!(count(10, 5, 3, 1).plus(count(200, 100, 60, 20)), count(210, 105, 63, 21));
    let side = |sides, gained, gained_squared| SideCounts { sides, gained, gained_squared };
    assert_eq!(side(3, 4, 10).plus(side(20, 50, 300)), side(23, 54, 310));
}

/// Gains of 0, 1 and 3: the mean is 4/3 and q = 4 / (4 + 3). The variance is 7/3, so the
/// standard error is sqrt(7/9) / (4/3 * 7/3) = 0.28347.
#[test]
fn lambda_and_its_error_by_hand() {
    let counts = SideCounts { sides: 3, gained: 4, gained_squared: 10 };
    assert_relative_eq!(counts.lambda_with_drop(), -(4f64 / 7.0).ln(), max_relative = 1e-14);
    assert_relative_eq!(counts.lambda_error(), 0.283_473_354_756_9, max_relative = 1e-10);
}

/// A small version of the run in `docs/chance_regions/simulation.md`, for every test run.
///
/// The exact counts are recorded from a run, not worked out. If they change, the random numbers
/// have changed and the published tables have to be drawn again. The sides use u = 0.6, where a
/// drop of 8 or 10 instead of 9 is more than 7 standard errors off; at 0.5 it is about 1.
#[test]
fn a_small_simulation_agrees_with_the_formulas() {
    let walk = ChanceWalk::new(0.5).unwrap();
    let share = walk.seed_probability(18, 30).unwrap().low;
    let excursions = Excursions { u: 0.5, k: 18, score: 30 };
    let counts = excursions.draw(Until::Reached(20_000), &mut random_stream(3, 20));
    let recorded =
        SeedCounts { drawn: 46_641, reached: 20_000, seeded: 3_769, seeded_on_arrival: 3_463 };
    assert_eq!(counts, recorded);
    let counted = counts.seeded as f64 / 20_000.0;
    println!("{counts:?} formula {share}");
    let error = (share * (1.0 - share) / 20_000.0).sqrt();
    assert!((counted - share).abs() < MOST_STANDARD_ERRORS * error);

    let sides = SideCounts::draw(0.6, 9, 50_000, &mut random_stream(3, 21));
    assert_eq!(sides, SideCounts { sides: 50_000, gained: 195_469, gained_squared: 1_720_471 });
    let lambda = ChanceWalk::new(0.6).unwrap().lambda_with_drop(9).unwrap();
    println!("{} +- {} formula {lambda}", sides.lambda_with_drop(), sides.lambda_error());
    assert!(
        (sides.lambda_with_drop() - lambda).abs() < MOST_STANDARD_ERRORS * sides.lambda_error()
    );
}

/// The same for the last seed case of the published table and for a drop of 8, with another
/// random seed. The case above has the lowest u, k and S, so on its own it would not notice
/// that one of them, or the random seed, is not used.
#[test]
fn other_cases_give_their_recorded_counts() {
    let excursions = Excursions { u: 0.6, k: 23, score: 72 };
    let counts = excursions.draw(Until::Reached(2_000), &mut random_stream(4, 1_023));
    let recorded = SeedCounts { drawn: 11_081, reached: 2_000, seeded: 103, seeded_on_arrival: 90 };
    assert_eq!(counts, recorded);
    let sides = SideCounts::draw(0.5, 8, 50_000, &mut random_stream(4, 1_022));
    assert_eq!(sides, SideCounts { sides: 50_000, gained: 79_315, gained_squared: 327_719 });
}

/// The predicted columns of the published tables hold what the formulas give now, and the
/// verdict in `docs/chance_regions/simulation.md` follows from the values beside them. The
/// columns worked out from the counts are worked out again. For the standard error of lambda
/// this uses that the gains of one side are geometric: with n sides and mean gain m it is
/// 1 / sqrt(n m (1+m)).
///
/// The share of walks that were kept has a prediction too: the chance of reaching S times
/// e^(lambda S), the factor by which paths to S are drawn too often.
/// 34.81 and 16.81 are the 1% points of chi-square with 18 and 6 degrees of freedom.
#[test]
fn the_published_simulation_agrees_with_the_formulas() {
    let near = |a: f64, b: f64| assert!((a - b).abs() < 1e-6, "table {a}, formula {b}");
    // These columns have 2 decimals, and the standard error they are divided by has 3 digits.
    let near_2 = |a: f64, b: f64| assert!((a - b).abs() < 0.03, "table {a}, worked out {b}");
    let seeds = published("simulated_seed_probability.tsv");
    let cases: Vec<_> = seeds.iter().map(|row| (row[0], row[1], row[2], row[4])).collect();
    let expected: Vec<_> = [(0.5, 30.0), (0.55, 42.0), (0.6, 72.0)]
        .into_iter()
        .flat_map(|(u, score)| (18..=23).map(move |k| (u, score, k as f64, 1e6)))
        .collect();
    assert_eq!(cases, expected);
    let (mut sum, mut sum_on_arrival, mut sum_kept) = (0.0, 0.0, 0.0);
    for row in seeds {
        let walk = ChanceWalk::new(row[0]).unwrap();
        let share = walk.seed_probability(row[2] as usize, row[1] as usize).unwrap().low;
        near(row[9], share);
        near(row[7], row[5] / row[4]);
        near(row[8], (row[7] * (1.0 - row[7]) / row[4]).sqrt());
        let variance = share * (1.0 - share) / row[4];
        near_2(row[10], (row[5] / row[4] - share) / variance.sqrt());
        sum += (row[5] / row[4] - share).powi(2) / variance;
        sum_on_arrival += (row[6] / row[4] - share).powi(2) / variance;
        // The page says that this wrong count is 7 to 12% too low.
        let too_low = 1.0 - row[6] / row[4] / share;
        assert!((0.065..0.125).contains(&too_low), "{too_low}");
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
    let cases: Vec<_> = sides.iter().map(|row| (row[0], row[1], row[2])).collect();
    let expected: Vec<_> =
        [0.5, 0.55, 0.6].into_iter().flat_map(|u| [8.0, 9.0].map(|drop| (u, drop, 2e6))).collect();
    assert_eq!(cases, expected);
    let mut sum = 0.0;
    for row in sides {
        let lambda = ChanceWalk::new(row[0]).unwrap().lambda_with_drop(row[1] as usize).unwrap();
        near(row[7], lambda);
        near(row[4], row[3] / (1.0 + row[3]));
        near(row[5], (1.0 + 1.0 / row[3]).ln());
        let error = 1.0 / (row[2] * row[3] * (1.0 + row[3])).sqrt();
        assert_relative_eq!(row[6], error, max_relative = 0.01);
        near_2(row[8], (row[5] - lambda) / row[6]);
        sum += ((row[5] - lambda) / row[6]).powi(2);
    }
    println!("sides {sum}");
    assert!(sum < 16.81);
}

/// The numbers typed into the page and the changelog are those of the tables.
#[test]
fn the_page_gives_the_numbers_of_the_tables() {
    let read = |name: &str| {
        let path = format!("{}/{name}", env!("CARGO_MANIFEST_DIR"));
        let text = std::fs::read_to_string(path).unwrap();
        text.split_whitespace().collect::<Vec<_>>().join(" ")
    };
    // Chi-square's chance of larger differences and the largest one.
    let verdict = |z: Vec<f64>| {
        let sum = z.iter().map(|z| z * z).sum();
        let chance = ChiSquared::new(z.len() as f64).unwrap().sf(sum);
        (chance, z.iter().fold(0.0f64, |most, z| most.max(z.abs())))
    };
    let seeds = published("simulated_seed_probability.tsv");
    let expected_error = |row: &[f64]| (row[9] * (1.0 - row[9]) / row[4]).sqrt();
    let (chance, most) =
        verdict(seeds.iter().map(|row| (row[7] - row[9]) / expected_error(row)).collect());
    let sides = published("simulated_lambda_with_drop.tsv");
    let (side_chance, side_most) =
        verdict(sides.iter().map(|row| (row[5] - row[7]) / row[6]).collect());
    let (counted, predicted) = (100.0 * seeds[0][7], 100.0 * seeds[0][9]);
    let page = read("docs/chance_regions/simulation.md");
    for text in [
        format!("{predicted:.2}% predicted and {counted:.2}% counted"),
        format!("{counted:.2}% of the regions hold a seed"),
        format!("The prediction is {predicted:.2}%"),
        format!("| 1,000,000 regions | yes | {chance:.2} | {most:.1} standard errors |"),
        format!("| 2,000,000 sides | yes | {side_chance:.2} | {side_most:.1} standard errors |"),
    ] {
        assert!(page.contains(&text), "{text}");
    }
    let changelog = read("CHANGELOG.md");
    assert!(changelog.contains(&format!("the largest difference is {most:.1} standard errors")));
    assert!(changelog.contains(&format!("6 cases, largest difference {side_most:.1} standard")));
}
