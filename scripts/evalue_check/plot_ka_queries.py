#!/usr/bin/env python3
"""Draw found over promised at E <= 1 for fits on 200 and on 1,000 database proteins.

    python plot_ka_queries.py docs/validation/ka_queries \
        --out docs/images/ka_queries_200_vs_1000_ecoli_yeast

Reads ecoli/ and yeast/ below the first folder, written by ka_queries_tables.py. The queries are
shuffled E. coli proteins, so every pair found is chance and 1 is right.
"""

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pubfig as pf  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

COLORS = {200: "#D55E00", 1000: "#0072B2"}
MARKERS = {200: "o", 1000: "s"}
QUERIES = "shuffled E. coli"


def rows(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def draws(folder):
    """{(alphabet, k, fitted proteins): [found over promised of each draw]}, in file order."""
    return {
        (r["alphabet"], int(r["k"]), int(r["fitted_proteins"])): [
            float(x) for x in r["draws"].split()
        ]
        for r in rows(folder / "readings.tsv")
        if r["queries"] == QUERIES and float(r["cutoff"]) == 1
    }


def draw_spread(ax, values, title):
    y, ticks = 0, {}
    for (alphabet, k, size), v in values.items():
        ticks[y] = f"{alphabet}, k = {k}: {size:,}"
        ax.plot([min(v), max(v)], [y, y], color=COLORS[size], lw=0.8, zorder=2)
        ax.plot(v, [y] * len(v), MARKERS[size], color=COLORS[size], mfc="white", ms=4, zorder=3)
        y += 1 if size == 200 else 1.6
    ax.axvline(1, color="black", lw=0.8, zorder=0)
    ax.set_yticks(list(ticks), ticks.values())
    ax.grid(axis="y", color="#E5E5E5", lw=0.3)
    ax.set_axisbelow(True)
    ax.set_xlim(-0.05, 1.05)
    ax.set_ylim(max(ticks) + 0.6, -0.6)
    ax.set_xlabel("pairs found / pairs promised at E ≤ 1")
    ax.set_title(title)


def draw_scores(ax, values, fits, alphabet, k):
    for size in COLORS:
        start = [
            float(r["lowest_score"])
            for r in fits
            if r["alphabet"] == alphabet
            and r["database"] == "E. coli"
            and int(r["fitted_proteins"]) == size
        ]
        ax.plot(start, values[alphabet, k, size], MARKERS[size], color=COLORS[size],
                mfc="white", ms=4)  # fmt: skip
    ax.axhline(1, color="black", lw=0.8, zorder=0)
    ax.set_ylim(-0.05, 1.05)
    ax.set_title(f"{alphabet}, k = {k},\nE. coli database")
    ax.set_xlabel("lowest score fitted (nats)")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("tables", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    ecoli, yeast = (draws(args.tables / name) for name in ("ecoli", "yeast"))
    fits = rows(args.tables / "ecoli" / "fits.tsv")

    pf.use_style()
    fig, axes = pf.figure(pf.TWO_COLUMN_MM, 125, nrows=2, ncols=6)
    grid = axes[0, 0].get_gridspec()
    for ax in axes.flat:
        ax.remove()
    a = fig.add_subplot(grid[0, :3])
    b = fig.add_subplot(grid[0, 3:], sharey=a)
    draw_spread(a, ecoli, "E. coli database")
    draw_spread(b, yeast, "yeast database")
    b.tick_params(labelleft=False)
    lower = [fig.add_subplot(grid[1, i : i + 2]) for i in (0, 2, 4)]
    settings = list(dict.fromkeys((alphabet, k) for alphabet, k, _ in ecoli))
    for ax, (alphabet, k) in zip(lower, settings, strict=True):
        draw_scores(ax, ecoli, fits, alphabet, k)
    lower[0].set_ylabel("pairs found / pairs promised\nat E ≤ 1")
    for ax, letter in zip((a, b, *lower), "abcde", strict=True):
        pf.panel_label(ax, letter)
    handles = [
        Line2D([], [], ls="none", marker=MARKERS[n], color=COLORS[n], mfc="white", ms=4,
               label=f"one draw of {n:,} fitted proteins")
        for n in COLORS
    ]  # fmt: skip
    handles.append(Line2D([], [], color="black", lw=0.8, label="1: found = promised"))
    fig.legend(handles=handles, loc="outside upper center", ncol=3, frameon=False,
               title="kmerseek; queries: shuffled E. coli proteins, so every pair is chance")  # fmt: skip
    pf.save(fig, str(args.out))


if __name__ == "__main__":
    main()
