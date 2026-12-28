//! The first figure of `docs/chance_regions/simulation.md`: what is counted, on five examples,
//! and the share that comes out for one case of `simulated_seed_probability.tsv`.

use std::path::Path;

use anyhow::{ensure, Context, Result};

use super::{number, rows, simulation::seed, simulation::thousands, Svg, INK, QUIET};

pub const HEIGHT: f64 = 650.0;
const LEFT: f64 = 40.0;
const BOLD: &str = r#"font-weight="bold""#;

/// Matches (1) and mismatches (0) of five regions of the first case, up to where the score
/// first reaches 30. They were drawn at random and then chosen so that one in five holds a
/// seed, about the share of all regions.
const EXAMPLES: [&str; 5] = [
    "111111011111111011111111111111110111110110111",
    "111111011011111111010111111111011011101111011111110111111",
    "111111111111111111110111110110111111110111",
    "111111111110101111111111111111011111110101110111",
    "111111111111011111111110111111011111110101111",
];

/// The case that the examples belong to: the first row of the table.
struct Case {
    score: usize,
    k: usize,
    reached: f64,
    counted: f64,
    error: f64,
    predicted: f64,
}

impl Case {
    fn read(folder: &Path) -> Result<Self> {
        let table = rows(folder, "simulated_seed_probability.tsv")?;
        let row = table.first().context("simulated_seed_probability.tsv is empty")?;
        Ok(Self {
            score: row[seed::SCORE].parse()?,
            k: row[seed::K].parse()?,
            reached: number(row, seed::REACHED)?,
            counted: 100.0 * number(row, seed::SHARE)?,
            error: 100.0 * number(row, seed::ERROR)?,
            predicted: 100.0 * number(row, seed::PREDICTED)?,
        })
    }
}

pub fn draw(svg: &mut Svg, folder: &Path) -> Result<()> {
    let case = Case::read(folder)?;
    let title = format!("How many lucky stretches hold {} matches in a row?", case.k);
    svg.text((LEFT, 36.0), 22, "start", BOLD, &title);
    key(svg, &case);
    for (i, example) in EXAMPLES.iter().enumerate() {
        stretch(svg, 108.0 + 57.0 * i as f64, example, &case)?;
    }
    let quiet = format!(r#"fill="{QUIET}""#);
    let note = format!(
        "Five examples, chosen so that one in five has a seed. Each is drawn up to score {}; the \
         count also follows what comes after.",
        case.score
    );
    svg.text((LEFT, 406.0), 15, "start", &quiet, &note);
    shares(svg, &case);
    Ok(())
}

/// Drawn before the marks it explains.
fn key(svg: &mut Svg, case: &Case) {
    let y = 60.0;
    svg.rect((LEFT, y), (16.0, 22.0), QUIET, QUIET, 1.0);
    svg.text((64.0, y + 16.0), 15, "start", "", "match, +1");
    svg.rect((170.0, y), (16.0, 22.0), "none", QUIET, 1.0);
    svg.text((194.0, y + 16.0), 15, "start", "", "mismatch, −2");
    svg.rect((324.0, y), (52.0, 22.0), "none", INK, 2.8);
    let text = format!("seed: {} or more matches in a row", case.k);
    svg.text((386.0, y + 16.0), 15, "start", "", &text);
}

/// The start and length of the longest run of matches.
fn longest_run(stretch: &str) -> (usize, usize) {
    let (mut best, mut start) = ((0, 0), 0);
    for run in stretch.split('0') {
        if run.len() > best.1 {
            best = (start, run.len());
        }
        start += run.len() + 1;
    }
    best
}

/// One square per position, and an outline around the seed if there is one.
fn stretch(svg: &mut Svg, top: f64, example: &str, case: &Case) -> Result<()> {
    let matches = example.matches('1').count();
    let score = matches.checked_sub(2 * (example.len() - matches));
    ensure!(score == Some(case.score), "{example} does not score {}", case.score);
    let (start, run) = longest_run(example);
    let verdict = if run >= case.k { "has a seed" } else { "no seed" };
    let label = format!("Scores {}. Longest run of matches is {run}: {verdict}", case.score);
    svg.text((LEFT, top + 12.0), 15, "start", "", &label);
    let square = 18.0;
    for (i, position) in example.chars().enumerate() {
        let fill = if position == '1' { QUIET } else { "none" };
        svg.rect((LEFT + square * i as f64, top + 20.0), (15.0, 20.0), fill, QUIET, 1.0);
    }
    if run >= case.k {
        let corner = (LEFT + square * start as f64 - 2.0, top + 18.0);
        svg.rect(corner, (square * run as f64 + 1.0, 24.0), "none", INK, 2.8);
    }
    Ok(())
}

/// Two whole bars, 0 to 100% of the regions. The part that holds a seed has the colour of the
/// outline around the seed above, not that of a match.
fn shares(svg: &mut Svg, case: &Case) {
    let (left, width) = (240.0, 900.0);
    let heading = format!("Of all lucky stretches that score {} or more:", case.score);
    svg.text((LEFT, 446.0), 19, "start", BOLD, &heading);
    svg.text((left, 474.0), 15, "start", "", "has a seed");
    let middle = left + width * (1.0 + case.predicted / 100.0) / 2.0;
    svg.text((middle, 474.0), 15, "middle", "", "no seed: a search never sees these");
    let bars = [("Formula", case.predicted, 484.0), ("Counted at random", case.counted, 534.0)];
    for (name, share, top) in bars {
        svg.text((LEFT, top + 24.0), 17, "start", BOLD, name);
        svg.rect((left, top), (width * share / 100.0, 36.0), INK, INK, 1.4);
        svg.rect((left, top), (width, 36.0), "none", INK, 1.4);
        let after = left + width * share / 100.0 + 12.0;
        svg.text((after, top + 24.0), 17, "start", BOLD, &format!("{share:.2}%"));
        let rest = format!("{:.2}%", 100.0 - share);
        svg.text((left + width - 12.0, top + 24.0), 17, "end", "", &rest);
    }
    for percent in [0.0, 50.0, 100.0] {
        let x = left + width * percent / 100.0;
        svg.line((x, 576.0), (x, 582.0), INK, 1.4);
        svg.text((x, 600.0), 15, "middle", "", &format!("{percent}%"));
    }
    let each = thousands(case.reached);
    let error = case.error;
    let note = format!("Counted in {each} random stretches; standard error {error:.2} points.");
    svg.text((LEFT, 632.0), 15, "start", &format!(r#"fill="{QUIET}""#), &note);
}
