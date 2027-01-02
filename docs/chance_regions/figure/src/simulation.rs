//! The second figure of `docs/chance_regions/simulation.md`: random walks counted, next to
//! what the formulas predict. All its numbers come from the two tables, so a rerun redraws it.
//! A table that the figure cannot show in full is an error.

use std::path::Path;

use anyhow::{ensure, Context, Result};

use super::{number, table, Panel, Point, Svg, BY_U, GRID, INK, LINE, QUIET};

/// The height of the page.
pub const HEIGHT: f64 = 651.0;
const TOP: f64 = 276.0;
const PLOT_HEIGHT: f64 = 290.0;
/// Half the length of the bars in panels b and c, in standard errors.
const BAR: f64 = 2.0;
/// The seed lengths along panel a.
const SEED_LENGTHS: [f64; 6] = [18.0, 19.0, 20.0, 21.0, 22.0, 23.0];
/// The highest share that panel a shows, in percent.
const MOST_PERCENT: f64 = 30.0;

/// Columns of `simulated_seed_probability.tsv`.
pub mod seed {
    /// The score S that a region has to reach.
    pub const SCORE: usize = 1;
    /// Matches in a row that make a seed.
    pub const K: usize = 2;
    /// Regions that reached the score.
    pub const REACHED: usize = 4;
    /// The share of those that hold a seed.
    pub const SHARE: usize = 7;
    /// The standard error of the share.
    pub const ERROR: usize = 8;
    /// The share that the formula gives.
    pub const PREDICTED: usize = 9;
    /// Counted minus predicted, in standard errors.
    pub const IN_ERRORS: usize = 10;
}

/// Columns of `simulated_lambda_with_drop.tsv`.
mod side {
    /// The drop at which a side stops.
    pub const DROP: usize = 1;
    /// Sides walked.
    pub const SIDES: usize = 2;
    /// Lambda from the counts.
    pub const LAMBDA: usize = 5;
    /// The standard error of lambda.
    pub const ERROR: usize = 6;
    /// The lambda that the formula gives.
    pub const PREDICTED: usize = 7;
    /// Counted minus predicted, in standard errors.
    pub const IN_ERRORS: usize = 8;
}

/// One case: its label under the axis, the difference from the prediction and the standard
/// error, both in percent of the prediction.
struct Difference {
    label: String,
    percent: f64,
    error: f64,
}

const SEEDS: &str = "simulated_seed_probability.tsv";
const SIDES: &str = "simulated_lambda_with_drop.tsv";
/// The column numbers above with the names that the header has to give them.
const SEED_COLUMNS: [(usize, &str); 8] = [
    (0, "u"),
    (seed::SCORE, "score"),
    (seed::K, "k"),
    (seed::REACHED, "reached"),
    (seed::SHARE, "share"),
    (seed::ERROR, "standard_error"),
    (seed::PREDICTED, "predicted"),
    (seed::IN_ERRORS, "difference_in_standard_errors"),
];
const SIDE_COLUMNS: [(usize, &str); 7] = [
    (0, "u"),
    (side::DROP, "drop"),
    (side::SIDES, "sides"),
    (side::LAMBDA, "lambda_with_drop"),
    (side::ERROR, "standard_error"),
    (side::PREDICTED, "predicted"),
    (side::IN_ERRORS, "difference_in_standard_errors"),
];

/// The rows of a table that has each of these columns at its number.
fn rows_with(folder: &Path, name: &str, columns: &[(usize, &str)]) -> Result<Vec<Vec<String>>> {
    let (header, rows) = table(folder, name)?;
    for (number, column) in columns {
        let there = header.get(*number).is_some_and(|name| name == column);
        ensure!(there, "{name}: {column} is not column {number} of {header:?}");
    }
    Ok(rows)
}

/// The rows of `simulated_seed_probability.tsv`.
pub fn seed_rows(folder: &Path) -> Result<Vec<Vec<String>>> {
    rows_with(folder, SEEDS, &SEED_COLUMNS)
}

/// Draws the whole figure from the two tables in `folder`.
pub fn draw(svg: &mut Svg, folder: &Path) -> Result<()> {
    let seeds = seed_rows(folder)?;
    let sides = rows_with(folder, SIDES, &SIDE_COLUMNS)?;
    title(svg, &seeds, &sides)?;
    key(svg);
    shares(svg, &seeds).context(SEEDS)?;
    both_differences(svg, &seeds, &sides)
}

/// Panels b and c, on the same scale.
fn both_differences(svg: &mut Svg, seeds: &[Vec<String>], sides: &[Vec<String>]) -> Result<()> {
    let regions = count_per_case(seeds, seed::REACHED).context(SEEDS)?;
    let walked = count_per_case(sides, side::SIDES).context(SIDES)?;
    let columns = (seed::K, seed::SHARE, seed::ERROR, seed::PREDICTED);
    let shares = by_u(seeds, columns, |row| format!(", S = {}", row[seed::SCORE]));
    let shares = shares.context(SEEDS)?;
    let columns = (side::DROP, side::LAMBDA, side::ERROR, side::PREDICTED);
    let lambdas = by_u(sides, columns, |_| String::new()).context(SIDES)?;
    let limit = limit(&[&shares, &lambdas]);
    let panel = Panel {
        x: (0.0, (seeds.len() + BY_U.len()) as f64),
        y: (-limit, limit),
        left: 480.0,
        top: TOP,
        width: 420.0,
        height: PLOT_HEIGHT,
    };
    let notes = [&format!("{regions} regions per case"), "0 = as predicted"];
    let heading = format!("The same {} cases, difference from predicted", seeds.len());
    svg.heading(&panel, "b", &heading, notes);
    differences(svg, &panel, "k", &shares);

    let x = (0.0, (sides.len() + BY_U.len()) as f64);
    let panel = Panel { x, left: 985.0, width: 190.0, ..panel };
    let notes = [&format!("{walked} sides per case"), "0 = as predicted"];
    svg.heading(&panel, "c", "λ on one side of a seed", notes);
    differences(svg, &panel, "Drop where a side stops", &lambdas);
    Ok(())
}

/// How much was counted per case, for the panel's note. An error unless it is the same in
/// every row and every row has a match chance that the figure draws.
fn count_per_case(table: &[Vec<String>], column: usize) -> Result<String> {
    let first = table.first().context("the table has no rows")?;
    for row in table {
        ensure!(BY_U.iter().any(|(u, _, _)| row[0] == *u), "no colour for u = {}", row[0]);
        ensure!(row[column] == first[column], "not every case has the same count");
    }
    Ok(thousands(number(first, column)?))
}

/// The end of the difference axis in percent: 2, or more if a case or its error bar needs it.
/// An even number, so that the tick halfway is a whole one.
fn limit(panels: &[&Vec<Group>]) -> f64 {
    let cases = panels.iter().flat_map(|groups| groups.iter()).flat_map(|(_, _, cases)| cases);
    let ends = cases.map(|case| case.percent.abs() + BAR * case.error);
    ends.map(|end| 2.0 * (end / 2.0).ceil()).fold(2.0, f64::max)
}

/// A whole number with commas between the thousands.
pub fn thousands(n: f64) -> String {
    let digits = format!("{n:.0}");
    let mut text = String::new();
    for (i, digit) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i) % 3 == 0 {
            text.push(',');
        }
        text.push(digit);
    }
    text
}

/// The largest difference is read from the tables, so the title cannot claim more than them.
fn title(svg: &mut Svg, seeds: &[Vec<String>], sides: &[Vec<String>]) -> Result<()> {
    let largest = |table: &[Vec<String>], column: usize| -> Result<f64> {
        let mut most = 0.0f64;
        for row in table {
            most = most.max(number(row, column)?.abs());
        }
        Ok(most)
    };
    let most = largest(seeds, seed::IN_ERRORS)?.max(largest(sides, side::IN_ERRORS)?);
    let cases = seeds.len() + sides.len();
    let text = format!(
        "Random walks against the formulas: the largest of {cases} differences is {most:.2} \
         standard errors"
    );
    svg.text((18.0, 34.0), 22, "start", r#"font-weight="bold""#, &text);
    // Of 24 normal deviates the largest is 2 or more with chance 1 - 0.9545^24 = 0.67, and
    // above 3.5 with chance 1 - 0.99953^24 = 0.01.
    ensure!(cases == 24, "the next line of text is about 24 cases, not {cases}");
    let scale = "If all 24 predictions are right, chance alone makes the largest difference 2 or \
                 more in 2 of 3 runs, and more than 3.5 in 1 of 100.";
    svg.text((18.0, 58.0), 15, "start", "", scale);
    Ok(())
}

/// Drawn before the marks it explains.
fn key(svg: &mut Svg) {
    let y = 88.0;
    svg.line((18.0, y), (48.0, y), BY_U[1].1, LINE);
    svg.text((56.0, y + 5.0), 15, "start", "", "predicted (wide line in a: u = 0.5)");
    svg.dot((322.0, y), 5.0, BY_U[1].1, INK);
    svg.text((336.0, y + 5.0), 15, "start", "", "counted (large circle in a: u = 0.5)");
    svg.line((620.0, y - 11.0), (620.0, y + 11.0), INK, 2.0);
    let bars = format!("{BAR} standard errors either way");
    svg.text((630.0, y + 5.0), 15, "start", "", &bars);
    let terms = [
        "Chance region: two unrelated sequences line up well by luck. Match +1, mismatch −2. S: \
         the score that a region has to reach.",
        "u: chance that a position matches, one shade each. Seed: k matches in a row. It counts \
         if the score is at S or above when it is complete, or later in the region.",
        "Side: the extension from a seed in one direction. Drop: how far its score is below its \
         best. λ: each extra point makes a high score e^λ times rarer.",
    ];
    for (i, line) in terms.iter().enumerate() {
        svg.text((18.0, y + 30.0 + 22.0 * i as f64), 15, "start", "", line);
    }
}

/// The scores of the three match chances, for the note of panel a.
fn scores(table: &[Vec<String>]) -> Result<String> {
    let mut scores = Vec::new();
    for (u, _, _) in BY_U {
        let row = table.iter().find(|row| row[0] == u).with_context(|| format!("no u = {u}"))?;
        scores.push(row[seed::SCORE].as_str());
    }
    Ok(format!("S = {} for u = {}", scores.join(", "), BY_U.map(|by| by.0).join(", ")))
}

/// The predicted and the counted share of one match chance in percent, each as a point over k.
/// An error unless every k is there once, in order, and every share fits.
fn share_points(table: &[Vec<String>], u: &str) -> Result<(Vec<Point>, Vec<Point>)> {
    let (mut predicted, mut counted) = (Vec::new(), Vec::new());
    for row in table.iter().filter(|row| row[0] == u) {
        let k = number(row, seed::K)?;
        predicted.push((k, 100.0 * number(row, seed::PREDICTED)?));
        counted.push((k, 100.0 * number(row, seed::SHARE)?));
    }
    let lengths = predicted.iter().map(|point| point.0);
    ensure!(
        lengths.eq(SEED_LENGTHS),
        "u = {u} needs a row for each k in {SEED_LENGTHS:?}, in order"
    );
    let mut shares = predicted.iter().chain(&counted).map(|point| point.1);
    let fits = shares.all(|share| (0.0..=MOST_PERCENT).contains(&share));
    ensure!(fits, "panel a shows shares of 0 to {MOST_PERCENT}%, and u = {u} has another");
    Ok((predicted, counted))
}

/// Panel a: the share of regions with a seed, predicted lines and counted circles.
fn shares(svg: &mut Svg, table: &[Vec<String>]) -> Result<()> {
    let panel = Panel {
        x: (16.4, 23.3),
        y: (0.0, MOST_PERCENT),
        left: 80.0,
        top: TOP,
        width: 310.0,
        height: PLOT_HEIGHT,
    };
    let notes = ["Of the chance regions that reach score S", &scores(table)?];
    svg.heading(&panel, "a", "Regions that hold a seed", notes);
    let titles = ("k, matches in a row", "Regions with a seed");
    svg.axes(&panel, (&SEED_LENGTHS, &[0.0, 10.0, 20.0, MOST_PERCENT]), titles, "%");
    let mut circles = Vec::new();
    for (u, colour, width) in BY_U {
        // u = 0.5 comes first and larger, so that it still shows under the next circle.
        let radius = if width > LINE { 8.5 } else { 4.5 };
        let (predicted, counted) = share_points(table, u)?;
        circles.extend(counted.into_iter().map(|point| (point, radius, colour)));
        svg.curve(&panel, &predicted, colour, width);
        let first = panel.at(predicted[0]);
        // White, so that the grid line does not run through the label.
        svg.rect((first.0 - 76.0, first.1 - 8.0), (64.0, 16.0), "#ffffff", "none", 0.0);
        svg.text((first.0 - 14.0, first.1 + 5.0), 15, "end", "", &format!("u = {u}"));
    }
    for (point, radius, colour) in circles {
        svg.dot(panel.at(point), radius, colour, INK);
    }
    Ok(())
}

/// The label of a match chance, its colour and its cases.
type Group = (String, &'static str, Vec<Difference>);

/// The cases of each match chance. The four column numbers are those
/// of the label, value, error and prediction.
fn by_u(
    table: &[Vec<String>],
    (label, value, error, predicted): (usize, usize, usize, usize),
    more: impl Fn(&[String]) -> String,
) -> Result<Vec<Group>> {
    let mut groups = Vec::new();
    for (u, colour, _) in BY_U {
        let rows: Vec<_> = table.iter().filter(|row| row[0] == u).collect();
        let first = rows.first().with_context(|| format!("no case for u = {u}"))?;
        let mut cases = Vec::new();
        for row in &rows {
            ensure!(more(row) == more(first), "u = {u} has more than one score");
            let predicted = number(row, predicted)?;
            ensure!(predicted > 0.0, "no difference in percent from a prediction of 0: {row:?}");
            cases.push(Difference {
                label: row[label].clone(),
                percent: 100.0 * (number(row, value)? / predicted - 1.0),
                error: 100.0 * number(row, error)? / predicted,
            });
        }
        groups.push((format!("u = {u}{}", more(first)), colour, cases));
    }
    Ok(groups)
}

/// Panel b or c: one circle per case with `BAR` standard errors either way, around 0.
fn differences(svg: &mut Svg, panel: &Panel, across: &str, groups: &[Group]) {
    let titles = (across, "Counted − predicted, % of predicted");
    let end = panel.y.1;
    svg.axes(panel, (&[], &[-end, -end / 2.0, 0.0, end / 2.0, end]), titles, "%");
    svg.line(panel.at((panel.x.0, 0.0)), panel.at((panel.x.1, 0.0)), QUIET, 2.0);
    let mut x = 1.0;
    for (i, (name, colour, cases)) in groups.iter().enumerate() {
        if i > 0 {
            svg.line(panel.at((x - 1.0, panel.y.0)), panel.at((x - 1.0, panel.y.1)), GRID, 1.2);
        }
        let middle = panel.at((x + (cases.len() - 1) as f64 / 2.0, panel.y.1));
        svg.text((middle.0, middle.1 - 8.0), 15, "middle", "", name);
        for case in cases {
            let (low, high) = (case.percent - BAR * case.error, case.percent + BAR * case.error);
            svg.line(panel.at((x, low)), panel.at((x, high)), INK, 2.0);
            svg.dot(panel.at((x, case.percent)), 4.5, colour, INK);
            let foot = panel.at((x, panel.y.0));
            svg.line(foot, (foot.0, foot.1 + 6.0), INK, 1.4);
            svg.text((foot.0, foot.1 + 23.0), 15, "middle", "", &case.label);
            x += 1.0;
        }
        x += 1.0;
    }
}
