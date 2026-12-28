//! The second figure of `docs/chance_regions/simulation.md`: random walks counted, next to what the
//! formulas predict. It says only what the two tables hold, so a rerun redraws it.

use std::path::Path;

use anyhow::{Context, Result};

use super::{number, rows, Panel, Svg, BY_U, GRID, INK, QUIET};

pub const HEIGHT: f64 = 560.0;
const TOP: f64 = 185.0;
const PLOT_HEIGHT: f64 = 290.0;

/// Columns of `simulated_seed_probability.tsv`.
pub mod seed {
    pub const SCORE: usize = 1;
    pub const K: usize = 2;
    pub const REACHED: usize = 4;
    pub const SHARE: usize = 7;
    pub const ERROR: usize = 8;
    pub const PREDICTED: usize = 9;
    pub const IN_ERRORS: usize = 10;
}

/// Columns of `simulated_lambda_with_drop.tsv`.
mod side {
    pub const DROP: usize = 1;
    pub const SIDES: usize = 2;
    pub const LAMBDA: usize = 5;
    pub const ERROR: usize = 6;
    pub const PREDICTED: usize = 7;
    pub const IN_ERRORS: usize = 8;
}

/// One case: its label under the axis, the difference from the prediction and the standard
/// error, both in percent of the prediction.
struct Difference {
    label: String,
    percent: f64,
    error: f64,
}

pub fn draw(svg: &mut Svg, folder: &Path) -> Result<()> {
    let seeds = rows(folder, "simulated_seed_probability.tsv")?;
    let sides = rows(folder, "simulated_lambda_with_drop.tsv")?;
    title(svg, &seeds, &sides)?;
    shares(svg, &seeds)?;

    let panel = Panel {
        x: (0.0, 21.0),
        y: (-2.0, 2.0),
        left: 480.0,
        top: TOP,
        width: 420.0,
        height: PLOT_HEIGHT,
    };
    let each = thousands(number(&seeds[0], seed::REACHED)?);
    let notes = [&format!("{each} regions per case"), "0 = exactly as predicted"];
    svg.heading(&panel, "b", "The same 18 cases, difference from predicted", notes);
    let columns = (seed::K, seed::SHARE, seed::ERROR, seed::PREDICTED);
    let groups = by_u(&seeds, columns, |row| format!(", S = {}", row[seed::SCORE]))?;
    differences(svg, &panel, "k", &groups);

    let panel = Panel { x: (0.0, 9.0), left: 985.0, width: 190.0, ..panel };
    let each = thousands(number(&sides[0], side::SIDES)?);
    let notes = [&format!("{each} sides per case"), "0 = exactly as predicted"];
    svg.heading(&panel, "c", "λ on one side of a seed", notes);
    let columns = (side::DROP, side::LAMBDA, side::ERROR, side::PREDICTED);
    let groups = by_u(&sides, columns, |_| String::new())?;
    differences(svg, &panel, "Drop at which it stops", &groups);
    Ok(())
}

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
        "Random walks against the formulas: the largest of {cases} differences is {most:.1} \
         standard errors"
    );
    svg.text((18.0, 34.0), 22, "start", r#"font-weight="bold""#, &text);
    // The key, before the marks it explains.
    let y = 66.0;
    svg.line((18.0, y), (48.0, y), BY_U[1].1, 5.0);
    svg.text((56.0, y + 5.0), 15, "start", "", "predicted, one shade per u");
    svg.dot((262.0, y), 5.0, "#ffffff", INK);
    svg.text((276.0, y + 5.0), 15, "start", "", "counted in random walks");
    svg.line((480.0, y - 11.0), (480.0, y + 11.0), INK, 2.0);
    svg.text((490.0, y + 5.0), 15, "start", "", "2 standard errors either way (b, c)");
    Ok(())
}

/// Panel a: the share of regions with a seed, predicted lines and counted circles.
fn shares(svg: &mut Svg, table: &[Vec<String>]) -> Result<()> {
    let panel = Panel {
        x: (16.4, 23.3),
        y: (0.0, 30.0),
        left: 80.0,
        top: TOP,
        width: 310.0,
        height: PLOT_HEIGHT,
    };
    let notes = ["Chance regions that reach score S,", "with no give-up margin"];
    svg.heading(&panel, "a", "Regions that hold a seed", notes);
    let ticks: Vec<f64> = (18..=23).map(f64::from).collect();
    let titles = ("k, matches in a row", "Regions with a seed");
    svg.axes(&panel, (&ticks, &[0.0, 10.0, 20.0, 30.0]), titles, "%");
    let mut counted = Vec::new();
    for (u, colour, _) in BY_U {
        let mut predicted = Vec::new();
        for row in table.iter().filter(|row| row[0] == u) {
            let k = number(row, seed::K)?;
            predicted.push((k, 100.0 * number(row, seed::PREDICTED)?));
            counted.push((k, 100.0 * number(row, seed::SHARE)?));
        }
        svg.curve(&panel, &predicted, colour, 5.0);
        let first = panel.at(*predicted.first().context("no case for a match chance")?);
        svg.text((first.0 - 11.0, first.1 + 5.0), 15, "end", "", &format!("u = {u}"));
    }
    for point in counted {
        svg.dot(panel.at(point), 5.0, "#ffffff", INK);
    }
    Ok(())
}

type Group = (String, Vec<Difference>);

/// The cases of each match chance. `columns` are the label, value, error and prediction.
fn by_u(
    table: &[Vec<String>],
    (label, value, error, predicted): (usize, usize, usize, usize),
    more: impl Fn(&[String]) -> String,
) -> Result<Vec<Group>> {
    let mut groups = Vec::new();
    for (u, _, _) in BY_U {
        let rows: Vec<_> = table.iter().filter(|row| row[0] == u).collect();
        let first = rows.first().context("no case for a match chance")?;
        let mut cases = Vec::new();
        for row in &rows {
            let predicted = number(row, predicted)?;
            cases.push(Difference {
                label: row[label].clone(),
                percent: 100.0 * (number(row, value)? / predicted - 1.0),
                error: 100.0 * number(row, error)? / predicted,
            });
        }
        groups.push((format!("u = {u}{}", more(first)), cases));
    }
    Ok(groups)
}

/// Panels b and c: one circle per case with two standard errors either way, around 0.
fn differences(svg: &mut Svg, panel: &Panel, across: &str, groups: &[Group]) {
    let titles = (across, "Counted − predicted, % of predicted");
    svg.axes(panel, (&[], &[-2.0, -1.0, 0.0, 1.0, 2.0]), titles, "%");
    svg.line(panel.at((panel.x.0, 0.0)), panel.at((panel.x.1, 0.0)), QUIET, 2.0);
    let mut x = 1.0;
    for (i, (name, cases)) in groups.iter().enumerate() {
        if i > 0 {
            svg.line(panel.at((x - 1.0, panel.y.0)), panel.at((x - 1.0, panel.y.1)), GRID, 1.2);
        }
        let middle = panel.at((x + (cases.len() - 1) as f64 / 2.0, panel.y.1));
        svg.text((middle.0, middle.1 - 8.0), 15, "middle", "", name);
        for case in cases {
            let (low, high) = (case.percent - 2.0 * case.error, case.percent + 2.0 * case.error);
            svg.line(panel.at((x, low)), panel.at((x, high)), INK, 2.0);
            svg.dot(panel.at((x, case.percent)), 4.5, "#ffffff", INK);
            let foot = panel.at((x, panel.y.0));
            svg.text((foot.0, foot.1 + 23.0), 15, "middle", "", &case.label);
            x += 1.0;
        }
        x += 1.0;
    }
}
