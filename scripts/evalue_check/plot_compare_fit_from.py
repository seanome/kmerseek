"""Draw every setting of compare_fit_from.py's tables, one row per alphabet and k-mer size.

The seed is one full matching k-mer.

usage: plot_compare_fit_from.py OUT_WITHOUT_SUFFIX COMPARE.tsv [COMPARE.tsv ...]
Left: distance from 1. Right: readings above 1.25, of 40. Lower is better in both.
Uses the matplotlib style in the folder named by PUBFIG (nature.mplstyle and pubfig.py).
"""

import csv
import os
import sys

sys.path.insert(0, os.environ["PUBFIG"])
import pubfig as pf  # noqa: E402
from alphabet_order import draw_headings, layout, rank  # noqa: E402

SAME, BEFORE, AFTER = "#999999", "#D55E00", "#0072B2"
PANELS = (("distance", "Mean |ln(found / expected)|, 0 is right"),
          ("above_limit", "Readings above 1.25, of 40"))  # fmt: skip


def load(paths):
    """(alphabet, k) to its rows, in the order alphabets are shown."""
    groups = {}
    for path in paths:
        with open(path) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                groups.setdefault((row["alphabet"], int(row["ksize"])), []).append(row)
    return sorted(groups.items(), key=lambda g: (rank(g[0][0]), g[0][1]))


def draw_row(ax, y, rows, column):
    for i, row in enumerate(sorted(rows, key=lambda r: (r["lambda_rule"], r["mask"]))):
        at = y + (i - 2.5) * 0.13
        before, after = row[f"{column}_before"], row[f"{column}_after"]
        if row["seed_is"] == "same":
            ax.plot(float(before), at, "o", color=SAME, ms=2.2, mew=0)
            continue
        if before and after:
            ax.plot([float(before), float(after)], [at, at], color=AFTER, lw=0.5, zorder=1)
        for value, colour, marker in ((before, BEFORE, "s"), (after, AFTER, "o")):
            if value:
                ax.plot(float(value), at, marker, color=colour, ms=2.8, mew=0, zorder=2)


def main(out, *paths):
    groups = load(paths)
    counts = {}
    for (alphabet, _), _ in groups:
        counts[alphabet] = counts.get(alphabet, 0) + 1
    by_alphabet, headings, bottom = layout(counts)
    heights = [y for alphabet in by_alphabet for y in by_alphabet[alphabet]]
    pf.use_style()
    fig, axs = pf.figure(pf.TWO_COLUMN_MM, min(170, 22 + 5.2 * bottom), ncols=2)
    for ax, (column, label) in zip(axs, PANELS):
        for i, (y, (_, rows)) in enumerate(zip(heights, groups, strict=True)):
            if i % 2:
                ax.axhspan(y - 0.5, y + 0.5, color="#f4f4f4", lw=0, zorder=0)
            draw_row(ax, y, rows, column)
        ax.set_ylim(bottom - 0.3, -0.6)
        ax.set_yticks(heights, [f"{a}, k = {k}" for (a, k), _ in groups])
        ax.set_xlabel(label)
        ax.set_xlim(left=-0.02 * ax.get_xlim()[1])
    axs[1].set_yticklabels([])
    draw_headings(axs[0], headings)
    axs[0].plot([], [], "o", color=SAME, ms=2.2, mew=0, label="same fit either way")
    axs[0].plot([], [], "s", color=BEFORE, ms=2.8, mew=0, label="default, where they differ")
    axs[0].plot([], [], "o", color=AFTER, ms=2.8, mew=0, label="from the seed (one matching k-mer), where they differ")
    pf.shared_legend(fig)
    for ax, letter in zip(axs, "ab"):
        pf.panel_label(ax, letter)
    pf.save(fig, out)


if __name__ == "__main__":
    main(*sys.argv[1:])
