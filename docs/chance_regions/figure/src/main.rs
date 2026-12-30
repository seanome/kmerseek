//! Draws the five figures of `docs/chance_regions`, each as SVG and PNG, or with
//! `--bit-scores` the three of `docs/bit_scores`.
//!
//! ```text
//! cargo run --release --example chance-region-figure --manifest-path docs/chance_regions/figure/Cargo.toml -- docs/chance_regions
//! cargo run --release --example chance-region-figure --manifest-path docs/chance_regions/figure/Cargo.toml -- --bit-scores docs/bit_scores
//! ```

mod bit_scores;
mod late_run;
mod simulation;
mod stretches;

use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use anyhow::{bail, ensure, Context, Result};
use resvg::{tiny_skia, usvg};

const WIDTH: f64 = 1200.0;
const HEIGHT: f64 = 1010.0;
const INK: &str = "#1b2a33";
const QUIET: &str = "#55636b";
const GRID: &str = "#e3e8ea";
/// Colour and line width per match probability, the same in every panel that compares them:
/// light to dark of one hue that no alphabet has. u = 0.5 is a wide band drawn first, so it
/// still shows where another line covers it.
const BY_U: [(&str, &str, f64); 3] =
    [("0.5", "#eb9fbd", 9.0), ("0.55", "#c2397a", LINE), ("0.6", "#5e1238", LINE)];
const LINE: f64 = 2.6;

type Point = (f64, f64);

/// A plot area: data ranges and where they sit on the page.
struct Panel {
    x: (f64, f64),
    y: (f64, f64),
    left: f64,
    top: f64,
    width: f64,
    height: f64,
}

impl Panel {
    fn at(&self, (x, y): Point) -> Point {
        let across = (x - self.x.0) / (self.x.1 - self.x.0);
        let up = (y - self.y.0) / (self.y.1 - self.y.0);
        (self.left + across * self.width, self.top + (1.0 - up) * self.height)
    }
}

struct Svg(String);

impl Svg {
    fn text(&mut self, (x, y): Point, size: u32, anchor: &str, style: &str, text: &str) {
        let text = text.replace('&', "&amp;").replace('<', "&lt;");
        let _ = writeln!(
            self.0,
            r#"<text x="{x:.1}" y="{y:.1}" font-size="{size}" text-anchor="{anchor}" {style}>{text}</text>"#
        );
    }

    fn line(&mut self, a: Point, b: Point, colour: &str, width: f64) {
        let _ = writeln!(
            self.0,
            r#"<line x1="{:.1}" y1="{:.1}" x2="{:.1}" y2="{:.1}" stroke="{colour}" stroke-width="{width}"/>"#,
            a.0, a.1, b.0, b.1
        );
    }

    fn curve(&mut self, panel: &Panel, points: &[Point], colour: &str, width: f64) {
        let path: Vec<String> =
            points.iter().map(|&p| panel.at(p)).map(|(x, y)| format!("{x:.1},{y:.1}")).collect();
        let _ = writeln!(
            self.0,
            r#"<polyline points="{}" fill="none" stroke="{colour}" stroke-width="{width}" stroke-linejoin="round"/>"#,
            path.join(" ")
        );
    }

    fn dot(&mut self, (x, y): Point, radius: f64, fill: &str, stroke: &str) {
        let _ = writeln!(
            self.0,
            r#"<circle cx="{x:.1}" cy="{y:.1}" r="{radius}" fill="{fill}" stroke="{stroke}" stroke-width="2.4"/>"#
        );
    }

    fn rect(&mut self, (x, y): Point, size: Point, fill: &str, stroke: &str, border: f64) {
        let _ = writeln!(
            self.0,
            r#"<rect x="{x:.1}" y="{y:.1}" width="{:.1}" height="{:.1}" fill="{fill}" stroke="{stroke}" stroke-width="{border}"/>"#,
            size.0, size.1
        );
    }

    fn heading(&mut self, panel: &Panel, letter: &str, title: &str, notes: [&str; 2]) {
        let left = panel.left - 62.0;
        self.text((left, panel.top - 78.0), 22, "start", r#"font-weight="bold""#, letter);
        self.text((left + 26.0, panel.top - 78.0), 19, "start", r#"font-weight="bold""#, title);
        for (i, note) in notes.iter().enumerate() {
            let y = panel.top - 55.0 + 19.0 * i as f64;
            self.text((left + 26.0, y), 15, "start", &format!(r#"fill="{QUIET}""#), note);
        }
    }

    fn axes(&mut self, panel: &Panel, ticks: (&[f64], &[f64]), titles: (&str, &str), unit: &str) {
        for &y in ticks.1 {
            let (a, b) = (panel.at((panel.x.0, y)), panel.at((panel.x.1, y)));
            self.line(a, b, GRID, 1.2);
            self.text(
                (a.0 - 9.0, a.1 + 5.0),
                15,
                "end",
                "",
                &format!("{y}{unit}").replace('-', "−"),
            );
        }
        let (origin, end) = (panel.at((panel.x.0, panel.y.0)), panel.at((panel.x.1, panel.y.0)));
        self.line(origin, end, INK, 1.4);
        for &x in ticks.0 {
            let at = panel.at((x, panel.y.0));
            self.line(at, (at.0, at.1 + 6.0), INK, 1.4);
            self.text((at.0, at.1 + 23.0), 15, "middle", "", &format!("{x}"));
        }
        let (middle, bottom) = (panel.left + panel.width / 2.0, panel.top + panel.height);
        self.text((middle, bottom + 47.0), 16, "middle", "", titles.0);
        let (x, y) = (panel.left - 48.0, panel.top + panel.height / 2.0);
        let turn = format!(r#"transform="rotate(-90 {x:.1} {y:.1})""#);
        self.text((x, y), 16, "middle", &turn, titles.1);
    }

    fn key_by_u(&mut self, panel: &Panel, notes: [String; 3]) {
        for (i, (u, colour, width)) in BY_U.iter().enumerate() {
            let x = panel.left + 5.0 + 157.0 * i as f64;
            let y = panel.top - 14.0;
            self.line((x, y), (x + 26.0, y), colour, *width);
            self.text((x + 33.0, y + 5.0), 15, "start", "", &format!("u = {u}{}", notes[i]));
        }
    }
}

/// The rows of a tab-separated table, without its header.
fn rows(folder: &Path, name: &str) -> Result<Vec<Vec<String>>> {
    Ok(table(folder, name)?.1)
}

/// The header and the rows of a tab-separated table.
fn table(folder: &Path, name: &str) -> Result<(Vec<String>, Vec<Vec<String>>)> {
    let path = folder.join(name);
    let text = fs::read_to_string(&path).with_context(|| path.display().to_string())?;
    let mut lines = text.lines().map(|l| l.split('\t').map(String::from).collect::<Vec<_>>());
    let header = lines.next().with_context(|| format!("{name} is empty"))?;
    let columns = header.len();
    let rows: Vec<_> = lines.collect();
    if let Some(row) = rows.iter().find(|row| row.len() != columns) {
        bail!("{name} has {columns} columns, but not in the row {row:?}");
    }
    Ok((header, rows))
}

/// A number from a table. NaN and infinity are errors: they cannot be drawn, and `f64::max`
/// would skip a NaN without a word.
fn number(row: &[String], column: usize) -> Result<f64> {
    let value: f64 = row[column].parse().with_context(|| format!("{row:?} column {column}"))?;
    ensure!(value.is_finite(), "{row:?} column {column} is not a finite number");
    Ok(value)
}

/// Panel a: k = 5 and score 6, a walk whose fifth match in a row comes after it reaches 6.
fn late_seed(svg: &mut Svg) {
    let panel = Panel {
        x: (0.0, 10.5),
        y: (0.0, 8.0),
        left: 80.0,
        top: 115.0,
        width: 460.0,
        height: 290.0,
    };
    svg.heading(
        &panel,
        "a",
        "A seed can be completed after the score is reached",
        [
            "Here a seed is 5 matches in a row (k = 5) and the score needed is 6; u = 0.5.",
            "93.1% of walks that reach 6 hold a seed, 85.9% already on arrival.",
        ],
    );
    let ticks: Vec<f64> = (0..=10).map(f64::from).collect();
    svg.axes(&panel, (&ticks, &[0.0, 2.0, 4.0, 6.0, 8.0]), ("Aligned position", "Score"), "");
    svg.line(panel.at((0.0, 6.0)), panel.at((10.5, 6.0)), INK, 1.6);
    let scores = [0.0, 1.0, 2.0, 3.0, 4.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0];
    let path: Vec<Point> = scores.iter().enumerate().map(|(i, &s)| (i as f64, s)).collect();
    svg.curve(&panel, &path, INK, LINE);
    for &point in &path[1..] {
        svg.dot(panel.at(point), 4.0, INK, INK);
    }
    svg.dot(panel.at((10.0, 7.0)), 7.0, INK, INK);
    let near = |x, y| panel.at((x, y));
    svg.text(near(4.9, 1.35), 15, "middle", "", "mismatch, −2");
    svg.text(near(0.1, 6.2), 15, "start", "", "score needed: 6");
    svg.text(near(8.7, 6.2), 15, "end", "", "reaches 6, longest run 4");
    svg.text(near(9.6, 7.15), 15, "end", "", "fifth match in a row, at 7");
}

/// Panel b: lambda against u, with every alphabet at the u of the E. coli proteins.
fn lambda(svg: &mut Svg, folder: &Path) -> Result<()> {
    let panel = Panel {
        x: (0.0, 1.0),
        y: (0.0, 4.0),
        left: 690.0,
        top: 115.0,
        width: 460.0,
        height: 290.0,
    };
    let alphabets = rows(folder, "alphabets.tsv")?;
    let without: Vec<&str> =
        alphabets.iter().filter(|row| row[4] != "supported").map(|row| row[0].as_str()).collect();
    let with = alphabets.len() - without.len();
    let mut title = format!("{with} of {} alphabets have a positive λ", alphabets.len());
    if !without.is_empty() {
        title += &format!(", not {}", without.join(", "));
    }
    svg.heading(
        &panel,
        "b",
        &title,
        [
            "Dots: each alphabet at the match probability u of the E. coli proteins.",
            "λ: each extra point makes a chance region e^λ times rarer.",
        ],
    );
    let (edge, bottom) = (panel.at((2.0 / 3.0, 4.0)), panel.at((1.0, 0.0)));
    let _ = writeln!(
        svg.0,
        r##"<rect x="{:.1}" y="{:.1}" width="{:.1}" height="{:.1}" fill="#eef0f1"/>"##,
        edge.0,
        edge.1,
        bottom.0 - edge.0,
        bottom.1 - edge.1
    );
    let titles = ("Chance that two unrelated residues match, u", "λ (per point of score)");
    svg.axes(&panel, (&[0.0, 0.25, 0.5, 0.75, 1.0], &[0.0, 1.0, 2.0, 3.0, 4.0]), titles, "");
    let middle = panel.at((0.833, 2.9));
    svg.text(middle, 15, "middle", "", "u ≥ 2/3:");
    svg.text((middle.0, middle.1 + 19.0), 15, "middle", "", "no positive λ");
    let mut points = Vec::new();
    for row in rows(folder, "lambda_and_k.tsv")? {
        points.push((number(&row, 0)?, number(&row, 1)?));
    }
    points.retain(|p| p.1 <= 4.0);
    points.push((2.0 / 3.0, 0.0));
    svg.curve(&panel, &points, INK, LINE);
    for row in &alphabets {
        let u = number(row, 1)?;
        let supported = row[4] == "supported";
        let at = panel.at((u, if supported { number(row, 2)? } else { 0.0 }));
        if supported {
            svg.dot(at, 4.5, "#ffffff", INK);
        } else {
            svg.text((at.0, at.1 - 6.0), 24, "middle", "", "×");
        }
        let label = format!("{} {u:.3}", row[0]);
        match row[0].as_str() {
            "protein20" | "dayhoff6" | "gbmr4" => {
                svg.text((at.0 + 11.0, at.1 - 7.0), 15, "start", "", &label)
            }
            "cys2" => svg.text((at.0 + 8.0, at.1 - 30.0), 15, "end", "", &label),
            _ => {}
        }
    }
    let hp: Vec<&Vec<String>> = alphabets.iter().filter(|r| r[0].starts_with("hp_")).collect();
    let mut hp_u = hp.iter().map(|row| number(row, 1)).collect::<Result<Vec<f64>>>()?;
    hp_u.sort_by(f64::total_cmp);
    let (lowest, highest) = hp_u.first().zip(hp_u.last()).context("no hp_ alphabets")?;
    let at = panel.at((*lowest, 0.36));
    let count = format!("{} hydrophobic-polar", hp.len());
    svg.text((at.0 - 6.0, at.1), 15, "end", "", &count);
    let range = format!("(HP) alphabets {lowest:.3}–{highest:.3}");
    svg.text((at.0 - 6.0, at.1 + 18.0), 15, "end", "", &range);
    Ok(())
}

/// The score of each u in the seed table, and lambda times that score, which is about equal.
fn scores_by_u(seeds: &[Vec<String>], lambdas: &[Vec<String>]) -> Result<String> {
    let mut scores = Vec::new();
    let mut sizes = Vec::new();
    for (u, _, _) in BY_U {
        let seed = seeds.iter().find(|row| row[0] == u).with_context(|| format!("no u = {u}"))?;
        let lambda = lambdas.iter().find(|r| r[0] == u).with_context(|| format!("no u = {u}"))?;
        scores.push(format!("{} for u = {u}", seed[1]));
        sizes.push(number(lambda, 1)? * number(seed, 1)?);
    }
    let mean = sizes.iter().sum::<f64>() / sizes.len() as f64;
    Ok(format!("Scores S: {} (λS near {mean:.0}).", scores.join(", ")))
}

/// Panel c: seed probability against k.
fn seeds(svg: &mut Svg, folder: &Path) -> Result<()> {
    let panel = Panel {
        x: (17.7, 23.3),
        y: (0.0, 30.0),
        left: 80.0,
        top: 625.0,
        width: 460.0,
        height: 290.0,
    };
    let table = rows(folder, "seed_probability.tsv")?;
    let scores = scores_by_u(&table, &rows(folder, "lambda_and_k.tsv")?)?;
    svg.heading(
        &panel,
        "c",
        "At k = 18 or more, most chance regions hold no seed",
        [
            "An upper limit on what search finds: giving up early loses some, most at u = 0.6.",
            &scores,
        ],
    );
    let ticks: Vec<f64> = (18..=23).map(f64::from).collect();
    let titles = ("k, matches in a row (one shared k-mer)", "Regions with a seed");
    svg.axes(&panel, (&ticks, &[0.0, 10.0, 20.0, 30.0]), titles, "%");
    svg.key_by_u(&panel, Default::default());
    for (u, colour, width) in BY_U {
        let mut points = Vec::new();
        for row in table.iter().filter(|row| row[0] == u) {
            points.push((number(row, 2)?, 100.0 * number(row, 3)?));
        }
        svg.curve(&panel, &points, colour, width);
        for &point in &points {
            svg.dot(panel.at(point), 2.6 + width / 2.0, colour, colour);
        }
    }
    Ok(())
}

/// The search's default give-up margin, and the score drop at which it then stops.
fn default_stop(folder: &Path) -> Result<(f64, f64)> {
    let table = rows(folder, "give_up_margin.tsv")?;
    let row = table.first().context("give_up_margin.tsv is empty")?;
    Ok((number(row, 0)?, number(row, 1)?))
}

/// Panel d: how much larger lambda is when the extension gives up after a drop.
fn drops(svg: &mut Svg, folder: &Path) -> Result<()> {
    let panel = Panel {
        x: (5.5, 30.5),
        y: (0.0, 40.0),
        left: 690.0,
        top: 625.0,
        width: 460.0,
        height: 290.0,
    };
    let (margin, stop) = default_stop(folder)?;
    let rule =
        format!("Search stops when the score has dropped by {stop} (give-up margin {margin:.1}).");
    svg.heading(
        &panel,
        "d",
        "Giving up early makes high scores rarer than λ says",
        ["One side of one extension. 0% means the stop changes nothing.", &rule],
    );
    let titles = ("Score drop at which the extension stops", "Increase in λ");
    svg.axes(
        &panel,
        (&[6.0, stop, 15.0, 20.0, 25.0, 30.0], &[0.0, 10.0, 20.0, 30.0, 40.0]),
        titles,
        "%",
    );
    svg.line(panel.at((stop, 0.0)), panel.at((stop, 37.0)), QUIET, 1.6);
    let note = panel.at((stop, 35.0));
    svg.text(
        (note.0 + 8.0, note.1),
        15,
        "start",
        "",
        &format!("kmerseek stops at {stop} (values in the key)"),
    );
    let table = rows(folder, "lambda_with_drop.tsv")?;
    let mut notes = Vec::new();
    for (u, colour, width) in BY_U {
        let mut points = Vec::new();
        for row in table.iter().filter(|row| row[0] == u) {
            let excess = 100.0 * (number(row, 3)? / number(row, 2)? - 1.0);
            points.push((number(row, 1)?, excess));
        }
        points.retain(|p| p.0 >= 6.0);
        svg.curve(&panel, &points, colour, width);
        for &point in points.iter() {
            svg.dot(panel.at(point), 1.3 + width / 2.0, colour, colour);
        }
        let at_stop = points.iter().find(|p| p.0 == stop).context("no such drop")?;
        notes.push(format!(": +{:.1}%", at_stop.1));
    }
    let notes = notes.try_into().expect("one note per match probability");
    svg.key_by_u(&panel, notes);
    Ok(())
}

/// One colour per alphabet, the same in both panels of the short-region figure.
const BY_ALPHABET: [(&str, &str); 4] = [
    ("protein20", "#1e3d6b"),
    ("dayhoff6", "#2d8a8f"),
    ("gbmr4", "#b5651d"),
    ("hp_lehninger2", "#7a4f9a"),
];
const SHORT_HEIGHT: f64 = 530.0;

fn key_by_alphabet(svg: &mut Svg, folder: &Path) -> Result<()> {
    let table = rows(folder, "mismatches_allowed.tsv")?;
    for (i, (name, colour)) in BY_ALPHABET.iter().enumerate() {
        let x = 18.0 + 290.0 * i as f64;
        svg.line((x, 24.0), (x + 26.0, 24.0), colour, 3.0);
        let row = table.iter().find(|row| row[0] == *name).context("alphabet not in the table")?;
        let label = format!("{name}: {}+ positions for {} bits", row[2], row[1]);
        svg.text((x + 33.0, 29.0), 15, "start", "", &label);
    }
    Ok(())
}

/// The number of bits that `mismatches_allowed.tsv` was written for.
fn region_bits(folder: &Path) -> Result<f64> {
    let table = rows(folder, "mismatches_allowed.tsv")?;
    number(table.first().context("mismatches_allowed.tsv is empty")?, 1)
}

/// Panel a: how many mismatches a region of each length can hold at `region_bits`.
fn mismatches(svg: &mut Svg, folder: &Path) -> Result<()> {
    let panel = Panel {
        x: (0.0, 61.0),
        y: (0.0, 20.0),
        left: 80.0,
        top: 145.0,
        width: 460.0,
        height: 290.0,
    };
    let bits = region_bits(folder)?;
    let title = format!("Short regions with few mismatches can be worth {bits} bits");
    let worth = format!("Most mismatches a region can hold and still be worth {bits} bits.");
    svg.heading(
        &panel,
        "a",
        &title,
        [
            &worth,
            "Dots: shortest region (length in the key). One more bit: half as many by chance.",
        ],
    );
    let ticks: Vec<f64> = (0..=6).map(|t| 10.0 * f64::from(t)).collect();
    let titles = ("Region length (positions)", "Mismatches allowed");
    svg.axes(&panel, (&ticks, &[0.0, 5.0, 10.0, 15.0, 20.0]), titles, "");
    let table = rows(folder, "mismatches_allowed.tsv")?;
    for (name, colour) in BY_ALPHABET {
        let mut points: Vec<Point> = Vec::new();
        for row in table.iter().filter(|row| row[0] == name && !row[4].is_empty()) {
            let (length, allowed) = (number(row, 3)?, number(row, 4)?);
            // Steps, because a region cannot hold part of a mismatch.
            if let Some(&(_, before)) = points.last() {
                points.push((length, before));
            }
            points.push((length, allowed));
        }
        svg.curve(&panel, &points, colour, LINE);
        let shortest = *points.first().context("no region is long enough")?;
        svg.dot(panel.at(shortest), 5.0, colour, colour);
    }
    Ok(())
}

/// Panel b: the shortest region that can be worth a number of bits.
fn shortest_regions(svg: &mut Svg, folder: &Path) -> Result<()> {
    let panel = Panel {
        x: (9.0, 41.0),
        y: (0.0, 60.0),
        left: 690.0,
        top: 145.0,
        width: 460.0,
        height: 290.0,
    };
    svg.heading(
        &panel,
        "b",
        "Searching less lets shorter regions count",
        [
            "Shortest region, with no mismatch, worth that many bits.",
            "Grey: 250 residues expect 1 chance region in a protein of 250, or in E. coli.",
        ],
    );
    let titles = ("Bits needed", "Shortest region (positions)");
    let ticks = [10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0];
    svg.axes(&panel, (&ticks, &[0.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0]), titles, "");
    let sizes = rows(folder, "search_size.tsv")?;
    for (name, label) in [("one_protein", "1 protein"), ("protein_file", "E. coli")] {
        let row = sizes.iter().find(|row| row[0] == name).with_context(|| format!("no {name}"))?;
        let bits = number(row, 3)?;
        let top = panel.at((bits, 57.0));
        svg.line(panel.at((bits, 0.0)), top, QUIET, 1.6);
        svg.text((top.0 - 7.0, top.1 + 8.0), 15, "end", "", label);
    }
    let bits = region_bits(folder)?;
    let bar = panel.at((bits, 46.0));
    svg.line(panel.at((bits, 0.0)), bar, INK, 1.6);
    svg.text((bar.0 + 7.0, bar.1 + 8.0), 15, "start", "", &format!("{bits} bits, panel a"));
    let table = rows(folder, "score_for_bits.tsv")?;
    let alphabets = rows(folder, "alphabets.tsv")?;
    for (name, colour) in BY_ALPHABET {
        let mut points: Vec<Point> = Vec::new();
        // No score is written where the bits formula does not hold.
        for row in table.iter().filter(|row| row[0] == name && !row[3].is_empty()) {
            points.push((number(row, 2)?, number(row, 3)?));
        }
        let (first, last) = points.first().zip(points.last()).context("alphabet has no scores")?;
        // Steps, because a score is a whole number: S points are worth (lambda S - ln K) / ln 2
        // bits, and from there on S + 1 are needed.
        let row = alphabets.iter().find(|row| row[0] == name).context("alphabet not in table")?;
        let (lambda, k) = (number(row, 2)?, number(row, 3)?);
        let mut steps = vec![*first];
        for score in first.1 as usize..last.1 as usize {
            let bits = (lambda * score as f64 - k.ln()) / std::f64::consts::LN_2;
            steps.extend([(bits, score as f64), (bits, score as f64 + 1.0)]);
        }
        steps.push(*last);
        svg.curve(&panel, &steps, colour, LINE);
        for &point in &points {
            svg.dot(panel.at(point), 2.6, colour, colour);
        }
    }
    Ok(())
}

fn page(height: f64) -> Svg {
    Svg(format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {WIDTH} {height}" width="{WIDTH}" height="{height}" font-family="Arial, Helvetica, Liberation Sans, sans-serif" fill="{INK}"><rect width="100%" height="100%" fill="#ffffff"/>
"##
    ))
}

fn save(mut page: Svg, height: f64, folder: &Path, name: &str) -> Result<()> {
    page.0.push_str("</svg>\n");
    let svg = page.0.as_str();
    let base = folder.join(name);
    let mut options = usvg::Options::default();
    options.fontdb_mut().load_system_fonts();
    let families = [
        usvg::fontdb::Family::Name("Arial"),
        usvg::fontdb::Family::Name("Helvetica"),
        usvg::fontdb::Family::Name("Liberation Sans"),
    ];
    let query = usvg::fontdb::Query { families: &families, ..Default::default() };
    // Without a font the drawing library leaves the text out and reports nothing.
    options.fontdb.query(&query).context("install Arial, Helvetica or Liberation Sans")?;
    let tree = usvg::Tree::from_str(svg, &options)?;
    let scale = 1.6;
    let size = ((WIDTH * scale) as u32, (height * scale) as u32);
    let mut image = tiny_skia::Pixmap::new(size.0, size.1).context("empty image")?;
    let zoom = tiny_skia::Transform::from_scale(scale as f32, scale as f32);
    resvg::render(&tree, zoom, &mut image.as_mut());
    // Written last, so that a missing font leaves both existing files as they are.
    fs::write(base.with_extension("svg"), svg)?;
    save_png(&image, &base.with_extension("png"))
}

/// Without the transparency channel, which this opaque page does not need, the file is less
/// than half as large.
fn save_png(image: &tiny_skia::Pixmap, path: &Path) -> Result<()> {
    let file = std::io::BufWriter::new(fs::File::create(path)?);
    let mut encoder = png::Encoder::new(file, image.width(), image.height());
    encoder.set_color(png::ColorType::Rgb);
    encoder.set_depth(png::BitDepth::Eight);
    encoder.set_compression(png::Compression::Best);
    encoder.set_adaptive_filter(png::AdaptiveFilterType::Adaptive);
    let mut writer = encoder.write_header()?;
    let pixels: Vec<u8> =
        image.pixels().iter().flat_map(|p| [p.red(), p.green(), p.blue()]).collect();
    writer.write_image_data(&pixels)?;
    writer.finish()?;
    Ok(())
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let folder = match args[..] {
        ["--bit-scores", folder] => return bit_scores::draw(Path::new(folder)),
        [folder] if !folder.starts_with("--") => Path::new(folder),
        _ => bail!("usage: chance-region-figure [--bit-scores] TABLE_FOLDER"),
    };
    // All five are drawn before the first is saved, so that a table with an error in it does not
    // leave a mix of old and new figures.
    let mut ecoli = page(HEIGHT);
    late_seed(&mut ecoli);
    lambda(&mut ecoli, folder)?;
    seeds(&mut ecoli, folder)?;
    drops(&mut ecoli, folder)?;
    let mut short = page(SHORT_HEIGHT);
    key_by_alphabet(&mut short, folder)?;
    mismatches(&mut short, folder)?;
    shortest_regions(&mut short, folder)?;
    let mut simulated = page(simulation::HEIGHT);
    simulation::draw(&mut simulated, folder)?;
    let mut examples = page(stretches::HEIGHT);
    stretches::draw(&mut examples, folder)?;
    let mut late = page(late_run::HEIGHT);
    late_run::draw(&mut late)?;
    save(ecoli, HEIGHT, folder, "chance_regions_ecoli")?;
    save(short, SHORT_HEIGHT, folder, "short_regions_ecoli")?;
    save(simulated, simulation::HEIGHT, folder, "simulated_chance_regions")?;
    save(examples, stretches::HEIGHT, folder, "simulated_stretches_with_a_seed")?;
    save(late, late_run::HEIGHT, folder, "run_completed_below_the_score")
}
