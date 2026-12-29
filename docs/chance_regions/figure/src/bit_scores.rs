//! The figures of `docs/bit_scores`: the penalty that suits each alphabet; how searches near
//! it scored against searches at the default penalty, by k; and the copy rate of one aligned
//! pair worked out residue by residue.

use std::fs;
use std::path::Path;

use anyhow::{ensure, Context, Result};

use crate::{number, page, rows, save, Panel, Point, Svg, GRID, INK, QUIET};

/// The first alphabet of each size group but the first.
const GROUP_STARTS: [&str; 4] = ["massspec18", "funcgroups8", "hp_lehninger_hpc3", "cys2"];
/// The calculated penalty.
const CALCULATED: &str = "#1e3d6b";
/// The default penalty of kmerseek, `DEFAULT_MISMATCH_PENALTY`, and searches at it.
const AT_DEFAULT: &str = "#b5651d";
const DEFAULT_PENALTY: f64 = 2.0;
/// Searches at the closest tested penalties: a wide pale band under a thin dark line, so that
/// both show where they coincide.
const BELOW: &str = "#8fc7c0";
const ABOVE: &str = "#5b2a6e";
const BOLD: &str = r#"font-weight="bold""#;

/// The rows of a table, after checking that its columns are the ones expected.
fn table(folder: &Path, name: &str, columns: &str) -> Result<Vec<Vec<String>>> {
    let path = folder.join(name);
    let text = fs::read_to_string(&path).with_context(|| path.display().to_string())?;
    let header = text.lines().next().unwrap_or_default().replace('\t', " ");
    ensure!(header == columns, "{}: columns are {header}", path.display());
    let rows = rows(folder, name)?;
    ensure!(!rows.is_empty(), "{}: no rows", path.display());
    Ok(rows)
}

/// The place of a value on the page, or an error when it is outside the panel.
fn inside(panel: &Panel, what: &str, (x, y): Point) -> Result<Point> {
    let fits = |value: f64, range: (f64, f64)| (range.0..=range.1).contains(&value);
    ensure!(fits(x, panel.x) && fits(y, panel.y), "{what}: ({x}, {y}) is outside its panel");
    Ok(panel.at((x, y)))
}

/// The calculated penalty of every alphabet, placed by ratio.
fn penalties(scores: &[Vec<String>]) -> Result<Svg> {
    let mut svg = page(PENALTIES_HEIGHT);
    let main: Vec<_> = scores.iter().filter(|row| row[0] == "20-30%").collect();
    let gaps = GROUP_GAP * GROUP_STARTS.len() as f64;
    let height = ROW * main.len() as f64 + gaps;
    let x = (0.1f64.log2(), 64f64.log2());
    let panel = Panel { x, y: (0.0, 1.0), left: 260.0, top: 122.0, width: 860.0, height };
    let bottom = panel.top + height;
    let at = |penalty: f64, y: f64| -> Result<Point> {
        Ok((inside(&panel, "penalty", (penalty.log2(), 0.0))?.0, y))
    };
    for tick in [0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0] {
        let foot = at(tick, bottom)?;
        svg.line((foot.0, panel.top), foot, GRID, 1.2);
        svg.line(foot, (foot.0, bottom + 6.0), INK, 1.4);
        svg.text((foot.0, bottom + 23.0), 15, "middle", "", &format!("{tick}"));
    }
    svg.line((panel.left, bottom), (panel.left + panel.width, bottom), INK, 1.4);
    let mut y = panel.top - ROW / 2.0;
    let heights: Vec<f64> = main
        .iter()
        .map(|row| {
            y += ROW + if GROUP_STARTS.contains(&row[1].as_str()) { GROUP_GAP } else { 0.0 };
            y
        })
        .collect();
    for &y in &heights {
        svg.line((panel.left, y), (panel.left + panel.width, y), GRID, 1.0);
    }
    svg.line(at(DEFAULT_PENALTY, panel.top)?, at(DEFAULT_PENALTY, bottom)?, AT_DEFAULT, 2.6);
    for (row, y) in main.into_iter().zip(heights) {
        let name = &row[1];
        let penalty = |range: &str| {
            let row = scores.iter().find(|row| row[0] == range && row[1] == *name);
            number(row.with_context(|| format!("no {name} at {range}"))?, 7)
        };
        svg.text((248.0, y + 5.0), 15, "end", "", name);
        svg.line(at(penalty("10-20%")?, y)?, at(penalty("40-50%")?, y)?, CALCULATED, 2.6);
        let dot = at(penalty("20-30%")?, y)?;
        svg.dot(dot, 5.0, CALCULATED, CALCULATED);
    }
    let middle = panel.left + panel.width / 2.0;
    let title = "Penalty for a mismatch when a match scores +1 (equal steps are equal ratios)";
    svg.text((middle, bottom + 47.0), 16, "middle", "", title);
    penalties_key(&mut svg);
    Ok(svg)
}

const PENALTIES_HEIGHT: f64 = 880.0;
const ROW: f64 = 26.0;
/// Extra space between two size groups.
const GROUP_GAP: f64 = 16.0;

fn penalties_key(svg: &mut Svg) {
    svg.text((40.0, 34.0), 19, "start", BOLD, "Large alphabets suit a smaller mismatch penalty");
    svg.dot((52.0, 60.0), 5.0, CALCULATED, CALCULATED);
    svg.text((72.0, 65.0), 15, "start", "", "calculated, for relatives 20–30% identical");
    svg.line((40.0, 86.0), (64.0, 86.0), CALCULATED, 2.6);
    let range = "calculated, from relatives 10–20% identical (left end) to 40–50% (right end)";
    svg.text((72.0, 91.0), 15, "start", "", range);
    svg.line((720.0, 50.0), (720.0, 70.0), AT_DEFAULT, 2.6);
    svg.text((734.0, 65.0), 15, "start", "", "2, the default penalty of kmerseek");
    let sources = "Class shares from E. coli proteins, relatives from Pfam alignments";
    svg.text((720.0, 91.0), 15, "start", &format!(r#"fill="{QUIET}""#), sources);
}

const COLUMNS: usize = 5;
/// Room for one small plot with its labels.
const PLOT: (f64, f64) = (232.0, 178.0);
const PLOTS_TOP: f64 = 190.0;
/// Every k with a fit at the default penalty, and the ratios that the plots show.
const KS: (f64, f64) = (3.0, 29.0);
const RATIOS: (f64, f64) = (0.25, 4.0);

fn gains_height(near: &[Vec<String>]) -> f64 {
    let lines = near.chunk_by(|a, b| a[0] == b[0]).count().div_ceil(COLUMNS);
    PLOTS_TOP + PLOT.1 * lines as f64
}

/// One small plot per alphabet: the score at the two closest tested penalties, divided by the
/// score at the default penalty and the same k.
fn gains(near: &[Vec<String>]) -> Result<Svg> {
    let plots: Vec<&[Vec<String>]> = near.chunk_by(|a, b| a[0] == b[0]).collect();
    let lines = plots.len().div_ceil(COLUMNS);
    let mut svg = page(gains_height(near));
    gains_key(&mut svg);
    for (i, searches) in plots.iter().enumerate() {
        let (column, line) = (i % COLUMNS, i / COLUMNS);
        let panel = Panel {
            x: KS,
            y: (RATIOS.0.log2(), RATIOS.1.log2()),
            left: 52.0 + PLOT.0 * column as f64,
            top: PLOTS_TOP + PLOT.1 * line as f64,
            width: PLOT.0 - 46.0,
            height: PLOT.1 - 72.0,
        };
        gain(&mut svg, &panel, searches)?;
    }
    svg.text((600.0, PLOTS_TOP + PLOT.1 * lines as f64 - 18.0), 16, "middle", "", "k-mer size k");
    Ok(svg)
}

fn gain(svg: &mut Svg, panel: &Panel, searches: &[Vec<String>]) -> Result<()> {
    let (right, bottom) = (panel.left + panel.width, panel.top + panel.height);
    for ratio in [0.5, 1.0, 2.0, 4.0] {
        let y = panel.at((KS.0, f64::log2(ratio))).1;
        let (colour, width) = if ratio == 1.0 { (AT_DEFAULT, 2.0) } else { (GRID, 1.2) };
        svg.line((panel.left, y), (right, y), colour, width);
        svg.text((panel.left - 7.0, y + 4.5), 13, "end", "", &format!("{ratio}"));
    }
    svg.line((panel.left, bottom), (right, bottom), INK, 1.4);
    for k in [5.0, 10.0, 15.0, 20.0, 25.0] {
        let x = panel.at((k, panel.y.0)).0;
        svg.line((x, bottom), (x, bottom + 5.0), INK, 1.4);
        svg.text((x, bottom + 19.0), 13, "middle", "", &format!("{k}"));
    }
    let first = &searches[0];
    svg.text((panel.left, panel.top - 26.0), 15, "start", BOLD, &first[0]);
    let tested: Vec<&str> =
        [&first[4], &first[6]].into_iter().filter(|c| !c.is_empty()).map(|c| c.as_str()).collect();
    let tested = format!("suits {}; tested {}", first[1], tested.join(" and "));
    svg.text((panel.left, panel.top - 9.0), 13, "start", "", &tested);
    for (column, colour, width, radius) in [(5, BELOW, 6.0, 4.0), (7, ABOVE, 1.8, 2.0)] {
        let mut points = Vec::new();
        for row in searches {
            let k = number(row, 2)?;
            if !row[column].is_empty() {
                let ratio = number(row, column)? / number(row, 3)?;
                points.push((k, inside(panel, &first[0], (k, ratio.log2()))?));
            } else if !row[column - 1].is_empty() {
                // Searched at this penalty, without a fit.
                let edge = if column == 5 { bottom - 7.0 } else { panel.top + 7.0 };
                cross(svg, (panel.at((k, panel.y.0)).0, edge));
            }
        }
        // A line joins two scores only when no k between them is missing.
        for ends in points.windows(2).filter(|ends| ends[1].0 - ends[0].0 == 1.0) {
            svg.line(ends[0].1, ends[1].1, colour, width);
        }
        for (_, point) in points {
            svg.dot(point, radius, colour, colour);
        }
    }
    Ok(())
}

/// The mark of a search without a score.
fn cross(svg: &mut Svg, (x, y): Point) {
    svg.line((x - 3.5, y - 3.5), (x + 3.5, y + 3.5), QUIET, 1.6);
    svg.line((x - 3.5, y + 3.5), (x + 3.5, y - 3.5), QUIET, 1.6);
}

fn gains_key(svg: &mut Svg) {
    let title = "Smaller penalties rank relatives better in most large alphabets, at short k";
    svg.text((40.0, 34.0), 19, "start", BOLD, title);
    svg.line((40.0, 60.0), (70.0, 60.0), BELOW, 6.0);
    svg.dot((55.0, 60.0), 4.0, BELOW, BELOW);
    let below = "closest tested penalty at or below the one that suits the alphabet";
    svg.text((80.0, 65.0), 15, "start", "", below);
    svg.line((40.0, 84.0), (70.0, 84.0), ABOVE, 1.8);
    svg.dot((55.0, 84.0), 2.0, ABOVE, ABOVE);
    svg.text((80.0, 89.0), 15, "start", "", "closest tested penalty above it, if under 2");
    svg.line((640.0, 60.0), (670.0, 60.0), AT_DEFAULT, 2.0);
    svg.text((680.0, 65.0), 15, "start", "", "1: the same as at a penalty of 2. Higher is better.");
    cross(svg, (655.0, 84.0));
    let missing = "no E-value fit: at the bottom for the lower penalty, at the top for the other";
    svg.text((680.0, 89.0), 15, "start", "", missing);
    let quiet = format!(r#"fill="{QUIET}""#);
    let axis = "Up: sensitivity divided by the sensitivity at a penalty of 2 and the same k. \
                Sensitivity is the mean share of a domain's true relatives";
    svg.text((40.0, 117.0), 15, "start", &quiet, axis);
    let data = "that kmerseek 0.5 ranks above the first hit from another fold (SCOPe40, 5,713 \
                domains searched against all). Equal steps are equal ratios. A k with no fit at 2 is \
                left out.";
    svg.text((40.0, 137.0), 15, "start", &quiet, data);
}

/// Part of the BH1 motif of human BCL2 and BAX, aligned: the pair of the test
/// `copy_rate_of_a_bh1_motif_worked_by_hand`.
const BH1: [(&str, &str); 2] = [("BCL2, 137–146", "LFRDG-VNWGR"), ("BAX, 99–109", "MFSDGNFNWGR")];

/// The pairs of residues that neither gap touches.
fn aligned() -> Vec<(u8, u8)> {
    let pairs = BH1[0].1.bytes().zip(BH1[1].1.bytes());
    pairs.filter(|&(a, b)| a != b'-' && b != b'-').collect()
}

/// The copy rate of the BH1 pair, with a bar between the residues that agree.
fn copy_rate_of_bh1() -> Svg {
    let mut svg = page(BH1_HEIGHT);
    let title = "Copy rate of one aligned pair, in the 20-letter alphabet protein20";
    svg.text((40.0, 38.0), 19, "start", BOLD, title);
    svg.line((52.0, 56.0), (52.0, 74.0), INK, 5.0);
    svg.text((68.0, 71.0), 15, "start", "", "the two residues are the same");
    svg.text((330.0, 71.0), 15, "start", "", "–  no residue here, so this position is not counted");
    let x = |i: usize| 230.0 + 60.0 * i as f64;
    for ((name, residues), y) in BH1.iter().zip([125.0, 195.0]) {
        svg.text((40.0, y), 16, "start", "", name);
        for (i, residue) in residues.replace('-', "–").chars().enumerate() {
            svg.text((x(i), y), 24, "middle", "", &residue.to_string());
        }
    }
    let columns = BH1[0].1.bytes().zip(BH1[1].1.bytes());
    for (i, _) in columns.enumerate().filter(|(_, (a, b))| a == b) {
        svg.line((x(i), 137.0), (x(i), 168.0), INK, 5.0);
    }
    for (i, line) in worked_out().iter().enumerate() {
        svg.text((40.0, 245.0 + 26.0 * i as f64), 16, "start", "", line);
    }
    svg
}

const BH1_HEIGHT: f64 = 330.0;

/// The copy rate of the BH1 pair in three steps.
fn worked_out() -> [String; 3] {
    let pairs = aligned();
    let (n, ways) = (pairs.len(), pairs.len() * pairs.len());
    let same = pairs.iter().filter(|(a, b)| a == b).count();
    let chance: usize =
        pairs.iter().map(|(a, _)| pairs.iter().filter(|(_, b)| a == b).count()).sum();
    let (agree, by_chance) = (same as f64 / n as f64, chance as f64 / ways as f64);
    let rate = (agree - by_chance) / (1.0 - by_chance);
    [
        format!("Agree: {same} of {n} positions."),
        format!("By chance: {chance} of the {ways} ways to pair a residue of one with one of the other."),
        format!("Copy rate = ({agree:.2} − {by_chance:.2}) / (1 − {by_chance:.2}) = {rate:.2}, where 0 is chance and 1 is always the same."),
    ]
}

/// Draws the figures from the tables in `folder`, and saves them there. All are drawn before
/// the first is saved, so that a wrong table changes none of them.
pub fn draw(folder: &Path) -> Result<()> {
    let scores = table(
        folder,
        "bit_scores.tsv",
        "identity alphabet u copy_rate match_rate match_bits mismatch_bits penalty average_bits \
         match_bits_at_default average_bits_at_default match_rate_suited_by_default \
         mismatches_survived",
    )?;
    let near = table(
        folder,
        "scope40_near_calculated.tsv",
        "alphabet calculated_penalty ksize score_at_default penalty_below score_below \
         penalty_above score_above",
    )?;
    let penalties = penalties(&scores)?;
    let gains = gains(&near)?;
    save(penalties, PENALTIES_HEIGHT, folder, "penalty_by_alphabet_pfam_ecoli")?;
    save(gains, gains_height(&near), folder, "gain_by_k_scope40")?;
    save(copy_rate_of_bh1(), BH1_HEIGHT, folder, "copy_rate_bcl2_bax_bh1")
}
