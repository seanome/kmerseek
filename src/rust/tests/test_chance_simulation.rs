//! Checks the walks of `chance_simulation` against a slow version that writes every score
//! down first and then looks the answer up, and the counts against `chance_regions`.

use approx::assert_relative_eq;
use rstest::rstest;
use statrs::distribution::{ChiSquared, ContinuousCDF};

use crate::chance_regions::{stopping_drop, ChanceWalk};
use crate::chance_simulation::{
    follow_excursion, one_side, raised_match_chance, random_stream, stream_number, Excursions,
    Held, SeedCounts, SideCounts, Until, MOST_PIECES,
};
use crate::search::DEFAULT_XDROP;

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
///
/// `counts` are the sequences that never reach S, that hold a seed on arrival, that complete one
/// only later, and that reach S without one. With k = 1 and S = 1 every sequence that starts with
/// a match counts at once, which is half of them. The other counts come from a separate program
/// written from the definition in `docs/chance_regions/simulation.md`.
#[rstest]
#[case(1, 1, [32_768, 32_768, 0, 0])]
#[case(3, 4, [60_855, 4_681, 0, 0])]
#[case(5, 6, [63_930, 1_390, 97, 119])]
#[case(6, 3, [57_344, 0, 1_190, 7_002])]
#[case(4, 8, [65_032, 504, 0, 0])]
fn the_fast_excursion_matches_the_written_out_one(
    #[case] k: usize,
    #[case] score: i64,
    #[case] counts: [u32; 4],
) {
    let mut counted = [0; 4];
    for matches in all_short_sequences() {
        let mut next = matches.iter().copied().chain(std::iter::repeat(false));
        let fast = follow_excursion(k, score, |_| next.next().unwrap());
        assert_eq!(fast, look_up_excursion(k, score, &matches), "k {k} S {score} {matches:?}");
        let kind = match fast {
            None => 0,
            Some(Held { seed_on_arrival: true, .. }) => 1,
            Some(Held { seed: true, .. }) => 2,
            Some(_) => 3,
        };
        counted[kind] += 1;
    }
    assert_eq!(counted, counts);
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
/// third the run ends at 7, one below, and the score climbs back to 8 without a new run of five.
/// The two cases with S = 8 are drawn in `docs/chance_regions/run_completed_below_the_score.png`.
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
/// ratio at u = 1/2, so 17.94 times fewer walks are needed. The standard error of that number
/// comes from the shares of walks that were kept.
#[test]
fn raising_the_match_chance_does_not_change_the_shares() {
    let excursions = Excursions { u: 0.5, k: 5, score: 6 };
    let n = 50_000;
    let plain = excursions.draw_with(0.5, Until::Reached(n), &mut random_stream(3, 0));
    let raised = excursions.draw(Until::Reached(n), &mut random_stream(3, 1));
    println!("plain {plain:?} raised {raised:?}");
    let fewer = plain.drawn as f64 / raised.drawn as f64;
    let golden = (1.0 + 5f64.sqrt()) / 2.0;
    let kept = |counts: SeedCounts| counts.reached as f64 / counts.drawn as f64;
    let error = ((2.0 - kept(plain) - kept(raised)) / n as f64).sqrt();
    assert_relative_eq!(fewer, golden.powi(6), max_relative = MOST_STANDARD_ERRORS * error);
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

/// The chi-square verdict needs independent cases, so no two pieces may share random numbers.
/// The published run has 24 cases.
#[test]
fn no_two_pieces_share_a_random_stream() {
    let numbers = (0..24).flat_map(|case| (0..MOST_PIECES).map(move |n| stream_number(case, n)));
    let different: std::collections::HashSet<u64> = numbers.collect();
    assert_eq!(different.len() as u64, 24 * MOST_PIECES);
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
/// drop of 8 or 10 instead of 9 is more than 5 standard errors off; at 0.5 it is about 1.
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

/// The columns of `simulated_seed_probability.tsv`, in the order in which the tests take a row
/// apart.
const SEED_COLUMNS: [&str; 11] = [
    "u",
    "score",
    "k",
    "drawn",
    "reached",
    "seeded",
    "seeded_on_arrival",
    "share",
    "standard_error",
    "predicted",
    "difference_in_standard_errors",
];

/// The same for `simulated_lambda_with_drop.tsv`.
const SIDE_COLUMNS: [&str; 9] = [
    "u",
    "drop",
    "sides",
    "mean_gain",
    "new_best_chance",
    "lambda_with_drop",
    "standard_error",
    "predicted",
    "difference_in_standard_errors",
];

fn read(name: &str) -> String {
    std::fs::read_to_string(format!("{}/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

/// The rows of a table in `docs/chance_regions/` that has these columns, in this order.
fn table<const N: usize>(name: &str, columns: [&str; N]) -> Vec<[f64; N]> {
    let text = read(&format!("docs/chance_regions/{name}"));
    let mut lines = text.lines().map(|line| line.split('\t').collect::<Vec<_>>());
    assert_eq!(lines.next().unwrap(), columns, "{name}");
    let numbers = lines.map(|line| line.iter().map(|entry| entry.parse().unwrap()).collect());
    numbers.map(|row: Vec<f64>| row.try_into().unwrap()).collect()
}

fn seed_rows() -> Vec<[f64; 11]> {
    table("simulated_seed_probability.tsv", SEED_COLUMNS)
}

fn side_rows() -> Vec<[f64; 9]> {
    table("simulated_lambda_with_drop.tsv", SIDE_COLUMNS)
}

/// The tables hold the cases and the counts per case that the page names. Search stops at the
/// larger of the two drops.
#[test]
fn the_published_simulation_has_the_cases_of_the_page() {
    let cases: Vec<_> = seed_rows().iter().map(|row| (row[0], row[1], row[2], row[4])).collect();
    let expected: Vec<_> = [(0.5, 30.0), (0.55, 42.0), (0.6, 72.0)]
        .into_iter()
        .flat_map(|(u, score)| (18..=23).map(move |k| (u, score, f64::from(k), 1e6)))
        .collect();
    assert_eq!(cases, expected);
    assert_eq!(stopping_drop(DEFAULT_XDROP).unwrap(), 9);
    let cases: Vec<_> = side_rows().iter().map(|row| (row[0], row[1], row[2])).collect();
    let expected: Vec<_> =
        [0.5, 0.55, 0.6].into_iter().flat_map(|u| [8.0, 9.0].map(|drop| (u, drop, 2e6))).collect();
    assert_eq!(cases, expected);
}

/// The predicted column holds what the formula gives now, and the columns worked out from the
/// counts are worked out again.
#[test]
fn the_published_shares_follow_from_their_counts() {
    for row in seed_rows() {
        let [u, score, k, _, reached, seeded, _, share, error, predicted, scaled] = row;
        let near = |column: &str, table: f64, expected: f64, most: f64| {
            assert!(
                (table - expected).abs() < most,
                "u {u} k {k} {column}: {table}, not {expected}"
            )
        };
        let formula = ChanceWalk::new(u).unwrap().seed_probability(k as usize, score as usize);
        let formula = formula.unwrap().low;
        near("predicted", predicted, formula, 1e-6);
        near("share", share, seeded / reached, 1e-6);
        near("standard_error", error, (share * (1.0 - share) / reached).sqrt(), 1e-6);
        // This column has 2 decimals.
        let expected_error = (formula * (1.0 - formula) / reached).sqrt();
        let difference = (seeded / reached - formula) / expected_error;
        near("difference_in_standard_errors", scaled, difference, 0.006);
    }
}

/// The same for lambda. For its standard error this uses that the gains of one side are
/// geometric: with n sides and mean gain m it is 1 / sqrt(n m (1+m)).
#[test]
fn the_published_lambdas_follow_from_their_counts() {
    for row in side_rows() {
        let [u, drop, sides, mean_gain, new_best, lambda, error, predicted, scaled] = row;
        let near = |column: &str, table: f64, expected: f64, most: f64| {
            let place = format!("u {u} drop {drop} {column}");
            assert!((table - expected).abs() < most, "{place}: {table}, not {expected}")
        };
        let formula = ChanceWalk::new(u).unwrap().lambda_with_drop(drop as usize).unwrap();
        near("predicted", predicted, formula, 1e-6);
        near("new_best_chance", new_best, mean_gain / (1.0 + mean_gain), 1e-6);
        near("lambda_with_drop", lambda, (1.0 + 1.0 / mean_gain).ln(), 1e-6);
        let geometric = 1.0 / (sides * mean_gain * (1.0 + mean_gain)).sqrt();
        near("standard_error", error, geometric, 0.01 * geometric);
        // This column has 2 decimals, and the standard error it is divided by has 3 digits.
        near("difference_in_standard_errors", scaled, (lambda - formula) / error, 0.03);
    }
}

/// Differences in standard errors, one per case.
struct Differences {
    /// Of the counted share from the predicted one.
    seeds: Vec<f64>,
    /// Of the share that counts seeds on arrival only, which is wrong on purpose.
    seeds_on_arrival: Vec<f64>,
    /// Of the share of walks that were kept. Its prediction is the chance of reaching S times
    /// e^(lambda S), the factor by which walks to S are drawn too often.
    kept: Vec<f64>,
    /// Of the counted lambda from the predicted one.
    sides: Vec<f64>,
}

impl Differences {
    fn read() -> Self {
        let seeds = seed_rows();
        let share = |column: usize| {
            let scaled = move |row: &[f64; 11]| {
                let expected_error = (row[9] * (1.0 - row[9]) / row[4]).sqrt();
                (row[column] / row[4] - row[9]) / expected_error
            };
            seeds.iter().map(scaled).collect()
        };
        let kept = |[u, score, _, drawn, reached, ..]: &[f64; 11]| {
            let walk = ChanceWalk::new(*u).unwrap();
            let reach = walk.reach_probability(*score as usize).unwrap();
            let kept = reach * (walk.lambda() * score).exp();
            (reached / drawn - kept) / (kept * ((1.0 - kept) / reached).sqrt())
        };
        Self {
            seeds: share(5),
            seeds_on_arrival: share(6),
            kept: seeds.iter().map(kept).collect(),
            sides: side_rows().iter().map(|row| (row[5] - row[7]) / row[6]).collect(),
        }
    }
}

fn chi_square(differences: &[f64]) -> f64 {
    differences.iter().map(|z| z * z).sum()
}

fn largest(differences: &[f64]) -> f64 {
    differences.iter().fold(0.0, |most, z| most.max(z.abs()))
}

/// 34.81 and 16.81 are the 1% points of chi-square with 18 and 6 degrees of freedom.
#[test]
fn the_published_counts_agree_with_the_formulas() {
    let differences = Differences::read();
    assert!(chi_square(&differences.seeds) < 34.81);
    assert!(chi_square(&differences.kept) < 34.81);
    assert!(chi_square(&differences.sides) < 16.81);
    assert!(chi_square(&differences.seeds_on_arrival) > 34.81);
}

/// The formulas give 6.7 to 11.7% too low, and the range here leaves 4 standard errors on
/// either side for chance.
#[test]
fn counting_seeds_on_arrival_is_too_low() {
    for [u, _, k, _, reached, _, on_arrival, .., predicted, _] in seed_rows() {
        let too_low = 1.0 - on_arrival / reached / predicted;
        assert!((0.06..0.135).contains(&too_low), "u {u} k {k}: {too_low}");
    }
}

/// Checks that the page has each of these texts, wherever its lines break.
fn page_says(texts: &[String]) {
    let page = read("docs/chance_regions/simulation.md");
    let page = page.split_whitespace().collect::<Vec<_>>().join(" ");
    for text in texts {
        assert!(page.contains(text), "{text}");
    }
}

/// The smallest and the largest of these shares, in percent.
fn percent_range(shares: impl Iterator<Item = f64>) -> (f64, f64) {
    let start = (f64::MAX, f64::MIN);
    shares.fold(start, |(low, high), x| (low.min(100.0 * x), high.max(100.0 * x)))
}

/// The chance that the comparison rejects the shares when each is wrong by `error` of its value.
/// The sum of squares then has a noncentral chi-square distribution: an average of plain ones
/// with 18, 20, 22, ... degrees of freedom, weighted by a Poisson distribution whose mean is
/// half the noncentrality. The noncentrality is the sum of (error / standard error) squared.
fn chance_of_rejection(error: f64) -> f64 {
    let rows = seed_rows();
    let limit = ChiSquared::new(rows.len() as f64).unwrap().inverse_cdf(0.99);
    let squared = |[_, _, _, _, n, .., p, _]: &[f64; 11]| (error * p).powi(2) * n / (p * (1.0 - p));
    let mean = rows.iter().map(squared).sum::<f64>() / 2.0;
    let mut weight = (-mean).exp();
    let mut chance = 0.0;
    for i in 0..200 {
        chance += weight * ChiSquared::new((rows.len() + 2 * i) as f64).unwrap().sf(limit);
        weight *= mean / (i + 1) as f64;
    }
    chance
}

/// The page says how large a mistake in the shares the comparison finds.
#[test]
fn the_page_gives_the_mistake_that_the_comparison_finds() {
    // Without a mistake it rejects 1 time in 100. `inverse_cdf` is right to 5 digits or so.
    assert_relative_eq!(chance_of_rejection(0.0), 0.01, max_relative = 1e-4);
    assert_relative_eq!(chance_of_rejection(0.0036), 0.9, epsilon = 0.02);
    assert_relative_eq!(chance_of_rejection(0.0026), 0.5, epsilon = 0.02);
    page_says(&["If all 18 shares were wrong by 0.36% of their value, the comparison would \
                 reject them 9 times in 10; at 0.26% only half the time"
        .to_string()]);
}

/// Ranges over the cases that the page gives.
#[test]
fn the_page_gives_the_ranges_of_the_cases() {
    let (seeds, sides) = (seed_rows(), side_rows());
    let errors = percent_range(seeds.iter().map(|row| row[8] / row[9]));
    let lambda_errors = percent_range(sides.iter().map(|row| row[6] / row[7]));
    let too_low = percent_range(seeds.iter().map(|row| 1.0 - row[6] / row[4] / row[9]));
    let reach = |row: &[f64; 11]| {
        ChanceWalk::new(row[0]).unwrap().reach_probability(row[1] as usize).unwrap()
    };
    let (rarest, commonest) = percent_range(seeds.iter().map(reach));
    let short = ChanceWalk::new(0.5).unwrap().seed_probability(10, 30).unwrap().low;
    let lambda_error = format!("{:.2}", lambda_errors.0);
    assert_eq!(lambda_error, format!("{:.2}", lambda_errors.1));
    page_says(&[
        format!(
            "The standard errors are {:.2} to {:.2}% of the predicted share, and {lambda_error}% \
             of the predicted λ.",
            errors.0, errors.1
        ),
        format!("gives shares {:.0} to {:.0}% too low", too_low.0, too_low.1),
        // From percent to walks in 10 million.
        format!("{:.1} to {:.1} walks in 10 million reach S", 1e5 * rarest, 1e5 * commonest),
        format!("the formula gives {:.1}% at k = 10", 100.0 * short),
    ]);
}

/// The numbers typed into the page are those of the tables.
#[test]
fn the_page_gives_the_numbers_of_the_tables() {
    let differences = Differences::read();
    // Cases, chi-square's chance of larger differences and the largest one.
    let verdict = |z: &[f64], counted: &str| {
        let chance = ChiSquared::new(z.len() as f64).unwrap().sf(chi_square(z));
        let (cases, most) = (z.len(), largest(z));
        format!("| {cases} | {counted} | yes | {chance:.2} | {most:.1} standard errors |")
    };
    let [u, score, k, _, _, _, _, share, error, predicted, _] = seed_rows()[0];
    let (counted, error, predicted) = (100.0 * share, 100.0 * error, 100.0 * predicted);
    page_says(&[
        format!("{predicted:.2}% predicted and {counted:.2}% counted"),
        format!(
            "- At u = {u}, k = {k} and score {score}, {counted:.2}% of the regions hold a seed \
             (standard error {error:.2} percentage points). The prediction is {predicted:.2}%."
        ),
        format!("up to {:.0} standard errors", largest(&differences.seeds_on_arrival)),
        format!(
            "| Share of regions with a seed {}",
            verdict(&differences.seeds, "1,000,000 regions")
        ),
        format!(
            "| λ on one side of a seed, stop at drop 8 or 9 {}",
            verdict(&differences.sides, "2,000,000 sides")
        ),
    ]);
}

/// The committed figures were drawn from the committed tables. Only the numbers written in them
/// are compared, in the SVG files.
#[test]
fn the_figures_give_the_numbers_of_the_tables() {
    let differences = Differences::read();
    let most = largest(&differences.seeds).max(largest(&differences.sides));
    let figure = read("docs/chance_regions/simulated_chance_regions.svg");
    let title = format!("the largest of 24 differences is {most:.2} standard errors");
    assert!(figure.contains(&title), "{title}");
    let figure = read("docs/chance_regions/simulated_stretches_with_a_seed.svg");
    let [.., share, _, predicted, _] = seed_rows()[0];
    for percent in [100.0 * share, 100.0 * predicted] {
        assert!(figure.contains(&format!(">{percent:.2}%<")), "{percent}");
    }
}

// Settings that make no sense are refused, even when no walk is drawn.

#[test]
#[should_panic(expected = "u must be above 0 and 3u below 2")]
#[cfg_attr(target_os = "macos", ignore = "a panic can abort the whole test program on a Mac")]
fn a_side_with_a_match_chance_of_two_thirds_is_refused() {
    let _ = SideCounts::draw(2.0 / 3.0, 9, 0, &mut random_stream(1, 0));
}

#[test]
#[should_panic(expected = "no raised match chance for u = 0.666")]
#[cfg_attr(target_os = "macos", ignore = "a panic can abort the whole test program on a Mac")]
fn a_region_with_a_match_chance_of_two_thirds_is_refused() {
    let excursions = Excursions { u: 2.0 / 3.0, k: 5, score: 6 };
    let _ = excursions.draw(Until::Drawn(0), &mut random_stream(1, 0));
}

#[test]
#[should_panic(expected = "k and the score must be at least 1")]
#[cfg_attr(target_os = "macos", ignore = "a panic can abort the whole test program on a Mac")]
fn a_seed_length_of_zero_is_refused() {
    let excursions = Excursions { u: 0.5, k: 0, score: 6 };
    let _ = excursions.draw(Until::Drawn(0), &mut random_stream(1, 0));
}

#[test]
#[should_panic(expected = "the drop must be at least 1")]
#[cfg_attr(target_os = "macos", ignore = "a panic can abort the whole test program on a Mac")]
fn a_drop_of_zero_is_refused() {
    let _ = SideCounts::draw(0.5, 0, 0, &mut random_stream(1, 0));
}

#[test]
#[should_panic(expected = "at most 1000 pieces")]
#[cfg_attr(target_os = "macos", ignore = "a panic can abort the whole test program on a Mac")]
fn a_piece_that_would_share_random_numbers_is_refused() {
    let _ = stream_number(0, MOST_PIECES);
}
