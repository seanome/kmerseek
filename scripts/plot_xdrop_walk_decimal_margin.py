"""Draw an extension whose drop equals a decimal give-up margin, and one that goes past it.

The case of `test_xdrop_walk_survives_a_drop_equal_to_a_decimal_margin` in
src/rust/search.rs with one match first: then four or five mismatches, then 20 matches, at a
mismatch penalty of 0.142 and a give-up margin of 0.568.

    python scripts/plot_xdrop_walk_decimal_margin.py --output docs/images/xdrop_walk_decimal_margin
"""

import argparse

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from plot_xdrop_walk import GIVE_UP_COLOR, KEPT_COLOR, SCORE_COLOR, walk

PENALTY, MARGIN = 0.142, 0.568


def drops(mismatches):
    """(positions kept, [(is a match, drop below the best score)] per position visited)."""
    query = "+" + "-" * mismatches + "+" * 20
    positions = range(len(query))
    kept, steps = walk(query, "+" * len(query), zip(positions, positions), PENALTY, MARGIN)
    best, rows = 0.0, []
    for position, _, score in steps:
        best = max(best, score)
        rows.append((query[position] == "+", best - score))
    return kept, rows


def draw(ax, mismatches, note, note_at):
    kept, rows = drops(mismatches)
    xs = range(1, len(rows) + 1)
    ax.axvspan(0.5, kept + 0.5, color=KEPT_COLOR, alpha=0.3, lw=0)
    ax.axhline(MARGIN, color=GIVE_UP_COLOR, ls="--", lw=1.4)
    ax.plot(xs, [drop for _, drop in rows], color=SCORE_COLOR, lw=1.2)
    for x, (match, drop) in zip(xs, rows):
        ax.plot(x, drop, "o" if match else "x", color=SCORE_COLOR, ms=6)
    ax.annotate(
        note, xy=(mismatches + 1, rows[mismatches][1]), xytext=note_at, fontsize=9, va="center",
        arrowprops={"arrowstyle": "-", "color": SCORE_COLOR, "lw": 0.8, "shrinkB": 6},
    )
    ax.set_title(
        f"1 match, {mismatches} mismatches, 20 matches: keeps {kept} of {mismatches + 21} positions",
        fontsize=10, loc="left",
    )
    ax.set_yticks([n * PENALTY for n in range(6)])
    ax.set_ylim(-0.05, 0.78)
    ax.set_ylabel("drop below the best score")


def plot():
    fig, (four, five) = plt.subplots(2, 1, figsize=(9, 6.6), sharex=True)
    draw(four, 4, "drop 0.568 equals the margin: the walk goes on\n"
         "(without the allowance for rounding it would stop here and keep 1)", (8, 0.40))
    draw(five, 5, "drop 0.710 is more than the margin: the walk stops", (8, 0.67))
    five.set_xlim(0.3, 26.7)
    five.set_xticks([1, 5, 10, 15, 20, 25])
    five.set_xlabel("position from the seed edge")
    fig.suptitle("An extension ends when the drop is more than the give-up margin, not equal to it\n"
                 f"(kmerseek; mismatch penalty {PENALTY}, give-up margin {MARGIN})", fontsize=11)
    fig.legend(
        handles=[
            Line2D([], [], color=SCORE_COLOR, marker="o", ls="", label="match: +1"),
            Line2D([], [], color=SCORE_COLOR, marker="x", ls="", label=f"mismatch: -{PENALTY}"),
            Line2D([], [], color=GIVE_UP_COLOR, ls="--", label=f"give-up margin: {MARGIN}"),
            Patch(color=KEPT_COLOR, alpha=0.3, label="positions kept"),
        ],
        loc="upper center", ncol=4, bbox_to_anchor=(0.5, 0.93), fontsize=9, frameon=False,
    )
    fig.subplots_adjust(left=0.1, right=0.98, bottom=0.08, top=0.835, hspace=0.2)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--output", required=True, help="path without extension; writes .png")
    fig = plot()
    fig.savefig(f"{parser.parse_args().output}.png", dpi=150)


if __name__ == "__main__":
    main()
