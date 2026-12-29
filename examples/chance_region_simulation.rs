//! Counts chance regions in random walks and compares the counts with `chance_regions`.
//!
//! cargo run --release --no-default-features --example chance_region_simulation -- first
//! cargo run --release --no-default-features --example chance_region_simulation -- pilot
//! cargo run --release --no-default-features --example chance_region_simulation -- final docs/chance_regions
//!
//! `first` draws one case, `pilot` a small run of all of them. `final` writes the two tables
//! that `docs/chance_regions/simulation.md` describes. The formulas are used only to fill in
//! the predicted columns of a table, after the walks of that table are drawn. The exit status
//! is an error if a count disagrees with its prediction, or if the count that is wrong on
//! purpose agrees. The tables are written first, so that they can be looked at.

use std::fmt::Write;
use std::path::Path;
use std::time::Instant;

use anyhow::{bail, ensure, Context, Result};
use kmerseek::chance_regions::ChanceWalk;
use kmerseek::chance_simulation::{random_stream, Excursions, SeedCounts, SideCounts, Until};
use rayon::prelude::*;
use statrs::distribution::{ChiSquared, ContinuousCDF};

/// The match chances, each with the score its excursions have to reach.
const MATCH_CHANCES: [(f64, i64); 3] = [(0.50, 30), (0.55, 42), (0.60, 72)];

/// Search stops at a drop of 9 at its default give-up margin of 8. 8 is what a stop at the
/// margin itself would be.
const DROPS: [i64; 2] = [8, 9];

/// The differences are called a disagreement when chance alone gives larger ones less often
/// than this. Set before the first walk was drawn.
const DISAGREES_BELOW: f64 = 0.01;

/// How much to draw per case, in pieces that each have their own random stream.
struct Size {
    /// Where the random numbers start, not a run of matches.
    random_seed: u64,
    /// Pieces per case, at most `MOST_PIECES`.
    pieces: u64,
    /// When to stop drawing excursions, per piece.
    excursions: Until,
    /// Sides to draw, per piece.
    sides: u64,
}

const PILOT: Size =
    Size { random_seed: 1, pieces: 1, excursions: Until::Drawn(25_000), sides: 200_000 };

/// 1,000,000 excursions that reach the score and 2,000,000 sides per case.
const FINAL: Size =
    Size { random_seed: 2, pieces: 100, excursions: Until::Reached(10_000), sides: 20_000 };

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let start = Instant::now();
    let as_expected = match args.as_slice() {
        ["first"] => {
            let (table, as_expected) = seed_table(&PILOT, &seed_cases()[..1])?;
            print!("{table}");
            as_expected
        }
        ["pilot"] => {
            let (seeds, sides) = (seed_table(&PILOT, &seed_cases())?, side_table(&PILOT)?);
            print!("{}\n{}", seeds.0, sides.0);
            seeds.1 && sides.1
        }
        ["final", folder] => {
            let (seeds, sides) = (seed_table(&FINAL, &seed_cases())?, side_table(&FINAL)?);
            let tables = [
                ("simulated_seed_probability.tsv", seeds.0),
                ("simulated_lambda_with_drop.tsv", sides.0),
            ];
            for (name, table) in tables {
                let path = Path::new(folder).join(name);
                std::fs::write(&path, table).with_context(|| path.display().to_string())?;
            }
            seeds.1 && sides.1
        }
        _ => bail!("usage: chance_region_simulation first | pilot | final FOLDER"),
    };
    eprintln!("{:.1} s", start.elapsed().as_secs_f64());
    ensure!(as_expected, "a comparison above did not come out as it should");
    Ok(())
}

/// The 18 seed cases: k = 18 to 23 for each match chance.
fn seed_cases() -> Vec<Excursions> {
    let cases = MATCH_CHANCES.iter();
    cases.flat_map(|&(u, score)| (18..=23).map(move |k| Excursions { u, k, score })).collect()
}

/// The most pieces a case can have before its random streams run into those of the next.
const MOST_PIECES: u64 = 1_000;

/// The random stream of one piece of a case. Cases are numbered from 0, sides after seeds,
/// so adding a case changes the numbers drawn for all cases after it.
fn stream(case: usize, piece: u64) -> u64 {
    assert!(piece < MOST_PIECES, "a case can have at most {MOST_PIECES} pieces");
    case as u64 * MOST_PIECES + piece
}

fn count_seeds(size: &Size, case: usize, excursions: &Excursions) -> SeedCounts {
    let draw = |piece| {
        excursions.draw(size.excursions, &mut random_stream(size.random_seed, stream(case, piece)))
    };
    (0..size.pieces).into_par_iter().map(draw).reduce(SeedCounts::default, SeedCounts::plus)
}

fn count_sides(size: &Size, case: usize, u: f64, drop: i64) -> SideCounts {
    let draw = |piece| {
        let rng = &mut random_stream(size.random_seed, stream(case, piece));
        SideCounts::draw(u, drop, size.sides, rng)
    };
    (0..size.pieces).into_par_iter().map(draw).reduce(SideCounts::default, SideCounts::plus)
}

/// Prints whether differences, each divided by its standard error, are too large together, and
/// returns whether they agree.
/// A case without counts has no difference, and that must not read as agreement.
fn report(what: &str, scaled: &[f64]) -> Result<bool> {
    ensure!(scaled.iter().all(|z| z.is_finite()), "{what}: a case has no usable count: {scaled:?}");
    let sum: f64 = scaled.iter().map(|z| z * z).sum();
    let chance = ChiSquared::new(scaled.len() as f64)?.sf(sum);
    let agrees = chance >= DISAGREES_BELOW;
    let verdict = if agrees { "agrees" } else { "disagrees" };
    let largest = scaled.iter().fold(0.0f64, |most, z| most.max(z.abs()));
    eprintln!(
        "{what}: {verdict}. chi-square {sum:.2} for {} cases, p = {chance:.3e}, largest \
         difference {largest:.2} standard errors",
        scaled.len()
    );
    Ok(agrees)
}

/// A difference with 2 decimals, without the "-0.00" that a small negative one would give.
fn two_decimals(z: f64) -> String {
    let text = format!("{z:.2}");
    if text == "-0.00" {
        "0.00".into()
    } else {
        text
    }
}

/// The table, and whether both comparisons came out as they should.
fn seed_table(size: &Size, cases: &[Excursions]) -> Result<(String, bool)> {
    let counts: Vec<SeedCounts> =
        cases.iter().enumerate().map(|(i, case)| count_seeds(size, i, case)).collect();
    let mut table = String::from(
        "u\tscore\tk\tdrawn\treached\tseeded\tseeded_on_arrival\tshare\tstandard_error\t\
         predicted\tdifference_in_standard_errors\n",
    );
    let (mut scaled, mut scaled_on_arrival) = (Vec::new(), Vec::new());
    for (case, n) in cases.iter().zip(&counts) {
        let predicted = ChanceWalk::new(case.u)?.seed_probability(case.k, case.score as usize)?.low;
        let reached = n.reached as f64;
        let share = n.seeded as f64 / reached;
        let error = (share * (1.0 - share) / reached).sqrt();
        // The error expected if the prediction is right, for the test.
        let expected_error = (predicted * (1.0 - predicted) / reached).sqrt();
        let z = (share - predicted) / expected_error;
        scaled.push(z);
        scaled_on_arrival.push((n.seeded_on_arrival as f64 / reached - predicted) / expected_error);
        let Excursions { u, k, score } = case;
        writeln!(
            table,
            "{u}\t{score}\t{k}\t{}\t{}\t{}\t{}\t{share:.6}\t{error:.6}\t{predicted:.6}\t{}",
            n.drawn,
            n.reached,
            n.seeded,
            n.seeded_on_arrival,
            two_decimals(z)
        )?;
    }
    let agrees = report("seed probability", &scaled)?;
    let wrong = report("wrong count on purpose (seeds on arrival only)", &scaled_on_arrival)?;
    Ok((table, agrees && !wrong))
}

/// The table, and whether the counts agree with the predictions.
fn side_table(size: &Size) -> Result<(String, bool)> {
    let first_case = seed_cases().len();
    let cases = MATCH_CHANCES.iter().flat_map(|&(u, _)| DROPS.map(|drop| (u, drop)));
    let counts: Vec<(f64, i64, SideCounts)> = cases
        .enumerate()
        .map(|(i, (u, drop))| (u, drop, count_sides(size, first_case + i, u, drop)))
        .collect();
    let mut table = String::from(
        "u\tdrop\tsides\tmean_gain\tnew_best_chance\tlambda_with_drop\tstandard_error\tpredicted\t\
         difference_in_standard_errors\n",
    );
    let mut scaled = Vec::new();
    for (u, drop, n) in &counts {
        let predicted = ChanceWalk::new(*u)?.lambda_with_drop(*drop as usize)?;
        let (lambda, error) = (n.lambda_with_drop(), n.lambda_error());
        let z = (lambda - predicted) / error;
        scaled.push(z);
        writeln!(
            table,
            "{u}\t{drop}\t{}\t{:.6}\t{:.6}\t{lambda:.6}\t{error:.6}\t{predicted:.6}\t{}",
            n.sides,
            n.mean_gain(),
            n.new_best_chance(),
            two_decimals(z)
        )?;
    }
    let agrees = report("lambda with a stop", &scaled)?;
    Ok((table, agrees))
}
