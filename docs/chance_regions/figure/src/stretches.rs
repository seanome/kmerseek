//! The first figure of `docs/chance_regions/simulation.md`: what is counted, on five examples,
//! and the share that comes out for one case of `simulated_seed_probability.tsv`.

use std::path::Path;

use anyhow::{ensure, Context, Result};

use super::simulation::{seed, seed_rows, thousands};
use super::{number, Svg, GRID, INK, QUIET};

/// The height of the page.
pub const HEIGHT: f64 = 696.0;
const LEFT: f64 = 40.0;
const BOLD: &str = r#"font-weight="bold""#;
/// What holds a seed, in both parts of the figure. No alphabet or match chance has this hue.
const SEED: &str = "#2e7d32";

/// Matches (1) and mismatches (0) of five regions of the first case, up to where the score
/// first reaches 30. They were drawn at random and then chosen so that one in five holds a
/// seed, about the share of all regions. They have 42 to 57 positions. Half of all regions of
/// this case take 60 or more.
const EXAMPLES_U: &str = "0.5";
const EXAMPLES: [&str; 5] = [
    "111111011111111011111111111111110111110110111",
    "111111011011111111010111111111011011101111011111110111111",
    "111111111111111111110111110110111111110111",
    "111111111110101111111111111111011111110101110111",
    "111111111111011111111110111111011111110101111",
];

/// The case that the examples belong to: the first row of the table.
struct Case {
    /// The chance that two unrelated residues match, a fraction as written in the table.
    u: String,
    /// The score that a region has to reach.
    score: usize,
    /// Matches in a row that make a seed.
    k: usize,
    /// How many regions reached the score.
    reached: f64,
    /// Counted share of those regions with a seed, in percent.
    counted: f64,
    /// Standard error of `counted`, in percentage points.
    error: f64,
    /// The share that the formula gives, in percent.
    predicted: f64,
}

impl Case {
    fn read(folder: &Path) -> Result<Self> {
        let table = seed_rows(folder)?;
        let row = table.first().context("simulated_seed_probability.tsv is empty")?;
        Ok(Self {
            u: row[0].clone(),
            score: row[seed::SCORE].parse()?,
            k: row[seed::K].parse()?,
            reached: number(row, seed::REACHED)?,
            counted: 100.0 * number(row, seed::SHARE)?,
            error: 100.0 * number(row, seed::ERROR)?,
            predicted: 100.0 * number(row, seed::PREDICTED)?,
        })
    }
}

/// Draws the whole figure from the tables in `folder`.
pub fn draw(svg: &mut Svg, folder: &Path) -> Result<()> {
    let case = Case::read(folder)?;
    let title = format!("How many chance regions hold {} matches in a row?", case.k);
    svg.text((LEFT, 36.0), 22, "start", BOLD, &title);
    let meaning = format!(
        "Chance region: two unrelated sequences line up well by luck. Match: both residues are in \
         the same class of the alphabet, here with chance u = {}.",
        case.u
    );
    svg.text((LEFT, 62.0), 15, "start", "", &meaning);
    key(svg, &case);
    ensure!(case.u == EXAMPLES_U, "the examples were drawn at u = {EXAMPLES_U}, not {}", case.u);
    let seeded = EXAMPLES.iter().filter(|example| longest_run(example).1 >= case.k).count();
    ensure!(seeded == 1, "{seeded} of the examples hold a seed of {}, not one in five", case.k);
    for (i, example) in EXAMPLES.iter().enumerate() {
        stretch(svg, 134.0 + 57.0 * i as f64, example, &case)?;
    }
    let quiet = format!(r#"fill="{QUIET}""#);
    let note = format!(
        "Five random examples, chosen so that one in five has a seed, each drawn up to where it first \
         scores {}. Half of all such regions take 60 positions or more.",
        case.score
    );
    svg.text((LEFT, 432.0), 15, "start", &quiet, &note);
    let later = format!(
        "The count goes on until the score is back at 0. A later run of {} counts if the score is \
         {} or more then or afterwards.",
        case.k, case.score
    );
    svg.text((LEFT, 452.0), 15, "start", &quiet, &later);
    shares(svg, &case);
    Ok(())
}

/// Drawn before the marks it explains.
fn key(svg: &mut Svg, case: &Case) {
    let y = 86.0;
    svg.rect((LEFT, y), (16.0, 22.0), QUIET, QUIET, 1.0);
    svg.text((64.0, y + 16.0), 15, "start", "", "match, +1");
    svg.rect((170.0, y), (16.0, 22.0), "none", QUIET, 1.0);
    svg.text((194.0, y + 16.0), 15, "start", "", "mismatch, −2");
    for i in 0..3 {
        svg.rect((326.0 + 18.0 * f64::from(i), y), (15.0, 20.0), QUIET, QUIET, 1.0);
    }
    svg.rect((324.0, y - 2.0), (55.0, 24.0), "none", SEED, 3.4);
    let text = format!("seed: {} or more matches in a row", case.k);
    svg.text((390.0, y + 16.0), 15, "start", "", &text);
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
    let mut score = 0;
    let steps = example.chars().map(|position| if position == '1' { 1 } else { -2 });
    let scores: Vec<i64> = steps.map(|step| (score += step, score).1).collect();
    let first = scores.iter().position(|&score| score == case.score as i64);
    let above_0 = scores.iter().all(|&score| score > 0);
    ensure!(
        above_0 && first == Some(example.len() - 1),
        "{example} does not first score {} at its end",
        case.score
    );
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
        svg.rect(corner, (square * run as f64 + 1.0, 24.0), "none", SEED, 3.4);
    }
    Ok(())
}

/// Two whole bars, 0 to 100% of the regions, light grey where there is no seed. The part that
/// holds a seed has the colour of the outline around the seed above, not that of a match.
fn shares(svg: &mut Svg, case: &Case) {
    let (left, width) = (240.0, 900.0);
    let heading = format!("Of all chance regions that score {} or more:", case.score);
    svg.text((LEFT, 492.0), 19, "start", BOLD, &heading);
    svg.text((left, 520.0), 15, "start", "", "has a seed");
    let middle = left + width * (1.0 + case.predicted / 100.0) / 2.0;
    let unseen =
        format!("no seed: a search with k = {} never sees these (the default k is 10)", case.k);
    svg.text((middle, 520.0), 15, "middle", "", &unseen);
    let bars = [("Predicted by formula", case.predicted, 530.0), ("Counted", case.counted, 580.0)];
    for (name, share, top) in bars {
        svg.text((LEFT, top + 24.0), 17, "start", BOLD, name);
        svg.rect((left, top), (width, 36.0), GRID, GRID, 1.4);
        svg.rect((left, top), (width * share / 100.0, 36.0), SEED, SEED, 1.4);
        let after = left + width * share / 100.0 + 12.0;
        svg.text((after, top + 24.0), 17, "start", BOLD, &format!("{share:.2}%"));
        let rest = format!("{:.2}%", 100.0 - share);
        svg.text((left + width - 12.0, top + 24.0), 17, "end", "", &rest);
    }
    for percent in [0.0, 50.0, 100.0] {
        let x = left + width * percent / 100.0;
        svg.line((x, 622.0), (x, 628.0), INK, 1.4);
        svg.text((x, 646.0), 15, "middle", "", &format!("{percent}%"));
    }
    let each = thousands(case.reached);
    let error = case.error;
    let note = format!(
        "Counted in {each} random regions that reached score {}; standard error {error:.2} \
         percentage points.",
        case.score
    );
    svg.text((LEFT, 678.0), 15, "start", &format!(r#"fill="{QUIET}""#), &note);
}
