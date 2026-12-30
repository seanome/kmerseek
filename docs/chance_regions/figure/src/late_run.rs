//! The third figure of `docs/chance_regions/simulation.md`: five matches in a row that are
//! completed below the score, after the score was reached. They count only if the score is
//! reached again.

use anyhow::{ensure, Context, Result};

use super::{Panel, Point, Svg, INK, LINE};

/// The height of the page.
pub const HEIGHT: f64 = 500.0;
/// The run of five. No other figure of the folder uses this colour.
const RUN: &str = "#e08a00";
const K: usize = 5;
const SCORE: i32 = 8;
/// The position at which both walks complete the run.
const COMPLETED: usize = 22;

/// Matches (1) and mismatches (0) of the two walks with S = 8 in the test
/// `a_seed_completed_below_the_score_counts_only_if_it_is_reached_again`. The first goes on
/// with mismatches, as in the test, until the region ends.
const WALKS: [&str; 2] = ["11110111101111000111110000", "11110111101111000111110111"];

/// Draws the two walks side by side.
pub fn draw(svg: &mut Svg) -> Result<()> {
    let titles = [
        format!("Never back at {SCORE}: no seed is counted"),
        format!("Back at {SCORE} afterwards: a seed is counted"),
    ];
    let same = WALKS[0].chars().zip(WALKS[1].chars()).take_while(|(a, b)| a == b).count();
    for (i, walk) in WALKS.iter().enumerate() {
        let panel = Panel {
            x: (0.0, 27.0),
            y: (-2.0, 10.0),
            left: 80.0 + 610.0 * i as f64,
            top: 115.0,
            width: 460.0,
            height: 310.0,
        };
        let notes = [
            format!("A seed is {K} matches in a row (k = {K}); the score needed is {SCORE}."),
            format!("Match +1, mismatch −2. The first {same} positions are the same in a and b."),
        ];
        svg.heading(&panel, ["a", "b"][i], &titles[i], [&notes[0], &notes[1]]);
        one_walk(svg, &panel, walk, i == 1)?;
    }
    Ok(())
}

/// The score after each position, starting at 0.
fn scores(walk: &str) -> Vec<i32> {
    let steps = walk.chars().map(|position| if position == '1' { 1 } else { -2 });
    std::iter::once(0)
        .chain(steps.scan(0, |score, step| {
            *score += step;
            Some(*score)
        }))
        .collect()
}

/// The axes, the key above the walk, and the walk. `back` says whether the score has to be
/// reached again after the run.
fn one_walk(svg: &mut Svg, panel: &Panel, walk: &str, back: bool) -> Result<()> {
    let scores = scores(walk);
    let before = &walk[..COMPLETED - K];
    let run = COMPLETED - K..=COMPLETED;
    ensure!(walk[COMPLETED - K..COMPLETED] == "1".repeat(K), "{walk}: no run at {COMPLETED}");
    ensure!(before.ends_with('0') && scores[COMPLETED] < SCORE, "{walk}: another run");
    ensure!(scores[COMPLETED..].contains(&SCORE) == back, "{walk}: wrong end");
    let ticks = [0.0, 5.0, 10.0, 15.0, 20.0, 25.0];
    let heights = [-2.0, 0.0, 2.0, 4.0, 6.0, 8.0, 10.0];
    svg.axes(panel, (&ticks, &heights), ("Aligned position", "Score"), "");
    let at = |x, y| panel.at((x, y));
    svg.line(at(0.3, 9.4), at(1.8, 9.4), RUN, 5.0);
    let key = format!("{K} matches in a row, completed at a score of {}", scores[COMPLETED]);
    svg.text(at(2.2, 9.22), 15, "start", "", &key);
    let needed = f64::from(SCORE);
    svg.line(at(0.0, needed), at(panel.x.1, needed), INK, 1.6);
    let path: Vec<Point> =
        scores.iter().enumerate().map(|(i, &s)| (i as f64, f64::from(s))).collect();
    svg.curve(panel, &path, INK, LINE);
    svg.curve(panel, &path[run.clone()], RUN, 5.0);
    for (i, &point) in path.iter().enumerate().skip(1) {
        let colour = if i > *run.start() && run.contains(&i) { RUN } else { INK };
        svg.dot(panel.at(point), 3.0, colour, colour);
    }
    labels(svg, panel, walk, back)
}

/// What happens where: the score is reached, and then the end of the region or the return.
fn labels(svg: &mut Svg, panel: &Panel, walk: &str, back: bool) -> Result<()> {
    let arrival = scores(walk).iter().position(|&score| score == SCORE);
    let arrival = arrival.with_context(|| format!("{walk} never reaches {SCORE}"))?;
    let longest = walk[..arrival].split('0').map(str::len).max().unwrap_or(0);
    ensure!(longest < K, "{walk} holds a seed when it reaches {SCORE}");
    let above = f64::from(SCORE) + 0.5;
    let at = |x, y| panel.at((x, y));
    svg.text(at(0.3, above), 15, "start", "", &format!("score needed: {SCORE}"));
    let reached = format!("reaches {SCORE}, longest run {longest}");
    svg.text(at(arrival as f64, above), 15, "middle", "", &reached);
    if back {
        svg.text(at(26.9, above), 15, "end", "", &format!("back at {SCORE}"));
    } else {
        svg.text(at(25.4, -1.15), 15, "end", "", "at 0 or below: the region ends");
    }
    Ok(())
}
