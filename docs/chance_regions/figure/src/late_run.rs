//! The third figure of `docs/chance_regions/simulation.md`: five matches in a row that are
//! completed below the score, after the score was reached. They count only if the score is
//! reached again.

use anyhow::{ensure, Result};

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
    let titles = ["Never back at 8: no seed is counted", "Back at 8 afterwards: a seed is counted"];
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
            "A seed is 5 matches in a row (k = 5); the score needed is 8.",
            "Match +1, mismatch −2. The first 22 positions are the same in a and b.",
        ];
        svg.heading(&panel, ["a", "b"][i], titles[i], notes);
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

fn one_walk(svg: &mut Svg, panel: &Panel, walk: &str, back: bool) -> Result<()> {
    let scores = scores(walk);
    let run = COMPLETED - K..=COMPLETED;
    ensure!(walk[COMPLETED - K..COMPLETED] == "1".repeat(K), "{walk}: no run at {COMPLETED}");
    ensure!(scores[14] == SCORE && scores[COMPLETED] == SCORE - 1, "{walk}: other scores");
    ensure!(scores[COMPLETED..].contains(&SCORE) == back, "{walk}: wrong end");

    let ticks = [0.0, 5.0, 10.0, 15.0, 20.0, 25.0];
    svg.axes(
        panel,
        (&ticks, &[-2.0, 0.0, 2.0, 4.0, 6.0, 8.0, 10.0]),
        ("Aligned position", "Score"),
        "",
    );
    svg.line(panel.at((0.0, 8.0)), panel.at((27.0, 8.0)), INK, 1.6);
    let path: Vec<Point> =
        scores.iter().enumerate().map(|(i, &s)| (i as f64, f64::from(s))).collect();
    svg.curve(panel, &path, INK, LINE);
    svg.curve(panel, &path[run.clone()], RUN, 5.0);
    for (i, &point) in path.iter().enumerate().skip(1) {
        let colour = if i > *run.start() && run.contains(&i) { RUN } else { INK };
        svg.dot(panel.at(point), 3.0, colour, colour);
    }
    let at = |x, y| panel.at((x, y));
    svg.text(at(0.3, 8.5), 15, "start", "", "score needed: 8");
    svg.text(at(14.0, 8.5), 15, "middle", "", "reaches 8, longest run 4");
    svg.line(at(6.6, 1.0), at(8.1, 1.0), RUN, 5.0);
    svg.text(at(8.5, 0.85), 15, "start", "", "five matches in a row, completed at 7");
    if back {
        svg.text(at(26.9, 8.5), 15, "end", "", "back at 8");
    } else {
        svg.text(at(25.4, -1.15), 15, "end", "", "at 0 or below: the region ends");
    }
    Ok(())
}
