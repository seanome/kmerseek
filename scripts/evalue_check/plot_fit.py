#!/usr/bin/env python3
"""Draw where r_database and K come from, one panel per --ka-survival-out file.

    P=tests/testdata/fasta/uniprotkb_BCL2_AND_model_organism_9606_2025_02_06.fasta.gz
    for n in 1 2; do
        kmerseek index --input $P --output on$n.db --alphabet hp_lehninger2 --ksize 19 \\
            --ka-min-shared-kmers $n --ka-survival-out on$n.csv
    done
    DATABASE="290 human proteins, hp_lehninger2 (hydrophobic AFGILMPVWY, polar CDEHKNQRST), k = 19"
    python scripts/evalue_check/plot_fit.py on1.csv on2.csv --database "$DATABASE" \\
        --out docs/images/ka_min_shared_kmers_fit_290_human_hp_lehninger2_k19

The panel on 2 is the fit that `the_default_fit_is_pinned` in
src/rust/tests/test_ka_min_shared_kmers.rs checks.
"""

import argparse
import csv
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pubfig as pf  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

COLORS = {1: "#D55E00", 2: "#0072B2"}  # as in plot_min_shared_kmers.py
FLOOR = 30  # MIN_BIN_COUNT in src/rust/evalue.rs
LAST_X = 25
DARK, BAND = "#555555", "#E5E5E5"


def per_bin(rows, column):
    """Regions in each bin. The file holds how many are in it or above it, blank for none."""
    at_least = [int(row[column] or 0) for row in rows] + [0]
    return [here - above for here, above in zip(at_least, at_least[1:])]


def draw_points(ax, x, counts, **style):
    drawn = [(at, n) for at, n in zip(x, counts) if n and at <= LAST_X]
    ax.plot(*zip(*drawn), ls="none", **style)


def draw(ax, path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    first = rows[0]
    shared = int(first["min_shared_kmers"])
    slope, width = float(first["r_database"]), float(first["bin_width"])
    x = [float(row["x"]) for row in rows]
    real = per_bin(rows, "n_regions_at_least")
    shuffled = per_bin(rows, "reference_n_regions_at_least")
    # The file's line is for regions at or above x. This share of them is in the bin itself.
    in_bin = 1 - math.exp(-slope * width)
    line = [
        (at, float(row["fitted_n_regions_at_least"]) * in_bin)
        for at, row in zip(x, rows)
        if row["in_fit"] == "true"
    ]
    ax.axvspan(line[0][0] - width / 2, line[-1][0] + width / 2, color=BAND, lw=0)
    ax.axhline(FLOOR, color="black", ls=":", lw=0.8)
    color = COLORS[shared]
    draw_points(ax, x, shuffled, marker="^", mfc="white", color=color)
    draw_points(ax, x, real, marker="o", color=color)
    ax.plot(*zip(*line), color="black", lw=1.2)
    ax.set_title(
        f"pairs sharing at least {shared} k-mer{'s' if shared > 1 else ''}: {sum(real):,} regions\n"
        f"r_database = {slope:.3f}, K = {float(first['k']):.4f}"
    )
    above = sum(n for at, n in zip(x, real) if at > LAST_X)
    ax.set_xlabel(f"region score λ·S in nats ({above:,} regions above {LAST_X} not drawn)")


def legend(fig, title):
    def mark(marker, fill, label):
        return Line2D([], [], ls="none", marker=marker, color=DARK, mfc=fill, label=label)

    def line(style, width, label):
        return Line2D([], [], color="black", ls=style, lw=width, label=label)

    handles = [
        mark("o", DARK, "200 of the proteins as queries"),
        mark("^", "white", "the same 200 shuffled, dipeptide counts kept"),
        line("-", 1.2, "fitted line: r_database is how steeply it falls, K its height"),
        Patch(color=BAND, lw=0, label="the bins the line is fitted to"),
        line(":", 0.8, f"{FLOOR} regions: a fitted bin holds at least this many of both"),
    ]
    fig.legend(handles=handles, loc="outside upper center", ncol=2, frameon=False, title=title)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("csv", nargs="+", type=Path)
    parser.add_argument("--database", required=True, help="proteins, alphabet and k")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    pf.use_style()
    fig, axes = pf.figure(pf.TWO_COLUMN_MM, 85, ncols=len(args.csv), sharey=True, squeeze=False)
    for ax, path in zip(axes[0], args.csv):
        draw(ax, path)
    axes[0, 0].set_ylabel("regions in each bin of 0.5")
    axes[0, 0].set_yscale("log")
    axes[0, 0].yaxis.set_major_formatter("{x:,.0f}")
    legend(fig, args.database)
    pf.save(fig, str(args.out))


if __name__ == "__main__":
    main()
