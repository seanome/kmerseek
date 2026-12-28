//! The figure of `docs/bit_scores`: the penalty that suits each alphabet, and how searches
//! near it scored against searches at the default penalty of 2.

use std::path::Path;

use anyhow::{Context, Result};

use crate::{number, page, rows, save, Panel, Point, Svg, GRID, INK, QUIET};

const HEIGHT: f64 = 880.0;
const TOP: f64 = 150.0;
const ROW: f64 = 26.0;
/// Extra space before the first alphabet of each of these, which starts a new size group.
const GROUP_STARTS: [&str; 3] = ["funcgroups8", "hp_lehninger_hpc3", "cys2"];
const GROUP_GAP: f64 = 16.0;
const CALCULATED: &str = "#1e3d6b";
const AT_TWO: &str = "#b5651d";
const DEFAULT_PENALTY: f64 = 2.0;
/// The largest penalty panel a has room for.
const LARGEST_PENALTY: f64 = 2.5;

/// Where each alphabet's row sits on the page.
fn heights(table: &[Vec<String>]) -> Vec<(String, f64)> {
    let mut y = TOP;
    let mut heights = Vec::new();
    for row in table {
        if GROUP_STARTS.contains(&row[0].as_str()) {
            y += GROUP_GAP;
        }
        heights.push((row[0].clone(), y));
        y += ROW;
    }
    heights
}

fn square(svg: &mut Svg, (x, y): Point) {
    svg.shape(
        &[(x - 8.0, y - 8.0), (x + 8.0, y - 8.0), (x + 8.0, y + 8.0), (x - 8.0, y + 8.0)],
        AT_TWO,
    );
}

/// A triangle that points up (`up` = 1) or down (-1).
fn triangle(svg: &mut Svg, (x, y): Point, up: f64) {
    svg.shape(&[(x, y - 7.0 * up), (x + 6.5, y + 5.0 * up), (x - 6.5, y + 5.0 * up)], CALCULATED);
}

fn vertical_axis(svg: &mut Svg, panel: &Panel, at: f64, label: &str) {
    let (top, bottom) = (panel.at((at, 1.0)), panel.at((at, 0.0)));
    svg.line(top, bottom, GRID, 1.2);
    svg.line(bottom, (bottom.0, bottom.1 + 6.0), INK, 1.4);
    svg.text((bottom.0, bottom.1 + 23.0), 15, "middle", "", label);
}

fn frame(svg: &mut Svg, panel: &Panel, title: &str) {
    svg.line(panel.at((panel.x.0, 0.0)), panel.at((panel.x.1, 0.0)), INK, 1.4);
    let middle = panel.left + panel.width / 2.0;
    svg.text((middle, panel.top + panel.height + 47.0), 16, "middle", "", title);
}

fn panel(left: f64, width: f64, x: (f64, f64), bottom: f64) -> Panel {
    let top = TOP - ROW / 2.0;
    Panel { x, y: (0.0, 1.0), left, top, width, height: bottom - top }
}

/// Panel a: the calculated penalties, placed by ratio.
fn penalties(svg: &mut Svg, scores: &Path, heights: &[(String, f64)], bottom: f64) -> Result<()> {
    let panel = panel(260.0, 420.0, (0.1f64.log2(), LARGEST_PENALTY.log2()), bottom);
    let x = |penalty: f64| panel.at((penalty.log2(), 0.0)).0;
    for tick in [0.1, 0.2, 0.5, 1.0, 2.0] {
        vertical_axis(svg, &panel, f64::log2(tick), &format!("{tick}"));
    }
    svg.line((x(DEFAULT_PENALTY), panel.top), (x(DEFAULT_PENALTY), bottom), AT_TWO, 2.6);
    let table = rows(scores, "bit_scores.tsv")?;
    for (name, y) in heights {
        svg.text((248.0, y + 5.0), 15, "end", "", name);
        let penalty = |range: &str| {
            let row = table.iter().find(|row| row[0] == range && row[1] == *name);
            number(row.with_context(|| format!("no {name} at {range}"))?, 7)
        };
        let main = penalty("20-30%")?;
        if main > LARGEST_PENALTY {
            svg.text((x(1.9), y + 5.0), 15, "end", "", &format!("{main:.0}, off this scale"));
            continue;
        }
        svg.line((x(penalty("10-20%")?), *y), (x(penalty("40-50%")?), *y), CALCULATED, 2.6);
        svg.dot((x(main), *y), 5.0, CALCULATED, CALCULATED);
    }
    frame(svg, &panel, "Penalty for a mismatch when a match scores +1");
    Ok(())
}

/// Panel b: the SCOPe40 score at a penalty of 2 and at the tested penalties next to the
/// calculated one.
fn searches(
    svg: &mut Svg,
    near: &[Vec<String>],
    heights: &[(String, f64)],
    bottom: f64,
) -> Result<()> {
    let panel = panel(740.0, 420.0, (0.0, 0.17), bottom);
    for tick in [0.0, 0.05, 0.1, 0.15] {
        vertical_axis(svg, &panel, tick, &format!("{tick}"));
    }
    for (row, (_, y)) in near.iter().zip(heights) {
        if row[3].is_empty() {
            svg.text((panel.left + 8.0, y + 5.0), 15, "start", "", "not searched");
            continue;
        }
        svg.text((1194.0, y + 5.0), 15, "end", "", &format!("k = {}", row[1]));
        let at = |column: usize| {
            Ok::<Point, anyhow::Error>((panel.at((number(row, column)?, 0.0)).0, *y))
        };
        square(svg, at(3)?);
        for (column, up) in [(5, -1.0), (7, 1.0)] {
            if !row[column].is_empty() {
                triangle(svg, at(column)?, up);
            }
        }
    }
    frame(svg, &panel, "Share of true relatives ranked above the first hit from another fold");
    Ok(())
}

fn key(svg: &mut Svg) {
    svg.text((18.0, 32.0), 22, "start", r#"font-weight="bold""#, "a");
    svg.text(
        (44.0, 32.0),
        19,
        "start",
        r#"font-weight="bold""#,
        "Large alphabets suit a smaller penalty",
    );
    svg.dot((52.0, 56.0), 5.0, CALCULATED, CALCULATED);
    svg.text((68.0, 61.0), 15, "start", "", "calculated, relatives 20–30% identical");
    svg.line((40.0, 80.0), (64.0, 80.0), CALCULATED, 2.6);
    svg.text((68.0, 85.0), 15, "start", "", "from 10–20% (left end) to 40–50% identical");
    svg.line((52.0, 94.0), (52.0, 114.0), AT_TWO, 2.6);
    svg.text((68.0, 109.0), 15, "start", "", "2, the default");
    svg.text((700.0, 32.0), 22, "start", r#"font-weight="bold""#, "b");
    svg.text(
        (726.0, 32.0),
        19,
        "start",
        r#"font-weight="bold""#,
        "Most large alphabets gain at short k (SCOPe40)",
    );
    triangle(svg, (734.0, 56.0), -1.0);
    svg.text(
        (750.0, 61.0),
        15,
        "start",
        "",
        "closest tested penalty at or below the calculated one",
    );
    triangle(svg, (734.0, 80.0), 1.0);
    svg.text((750.0, 85.0), 15, "start", "", "closest tested above it, if under 2");
    square(svg, (734.0, 104.0));
    svg.text((750.0, 109.0), 15, "start", "", "2, the default");
    svg.text((880.0, 109.0), 15, "start", &format!(r#"fill="{QUIET}""#), "Right is better.");
}

/// Draws the figure from the tables in `folder`, and saves it there.
pub fn draw(folder: &Path) -> Result<()> {
    let near = rows(folder, "scope40_near_calculated.tsv")?;
    let heights = heights(&near);
    let bottom = heights.last().context("no alphabets")?.1 + ROW / 2.0;
    let mut svg = page(HEIGHT);
    key(&mut svg);
    penalties(&mut svg, folder, &heights, bottom)?;
    searches(&mut svg, &near, &heights, bottom)?;
    save(svg, HEIGHT, folder, "bit_scores_pfam_scope40")
}
