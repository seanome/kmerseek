#!/usr/bin/env python3
"""Draws the chance pairs that shuffled E. coli and yeast queries find at E <= 10 without
chaining, over the number expected, with E-values fitted on real and on dipeptide-shuffled
sequences. The band is the range set before the run, 0.8 to 1.25.

    python scripts/plot_null_check.py <null_check.tsv of score_null_check.py> <out>
"""

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import polars as pl

import pubfig as pf

ROWS = [
    ("all", "all three together"),
    ("hp_lehninger2", "hp_lehninger2, k=15"),
    ("gbmr4", "gbmr4, k=10"),
    ("protein20", "protein20, k=5"),
]
FITS = [
    ("database", pf.OKABE_ITO["blue"], "o", "Fitted on real sequences (default)"),
    ("shuffled_dipeptide", pf.OKABE_ITO["orange"], "D", "Fitted on shuffled sequences"),
]


def main(path, out):
    table = pl.read_csv(path, separator="\t").filter(
        pl.col("cutoff") == 10, pl.col("target_length") == "all"
    )
    at = {row["alphabet"]: row for row in table.iter_rows(named=True)}
    pf.use_style()
    fig, ax = pf.figure(pf.ONE_COLUMN_MM, 55)
    ax.axvspan(
        0.8,
        1.25,
        color="#d9d9d9",
        lw=0,
        zorder=0,
        label="Set before the run: 0.8 to 1.25",
    )
    for fit, colour, marker, label in FITS:
        values = [at[a][f"pairs_{fit}_fit_over_expected"] for a, _ in ROWS]
        ax.plot(
            values, range(len(ROWS)), ls="", color=colour, marker=marker, label=label
        )
    ax.set_yticks(range(len(ROWS)), [name for _, name in ROWS])
    ax.set_ylim(len(ROWS) - 0.5, -0.5)
    ax.set_xlim(0, 3)
    ax.grid(axis="y")
    ax.set_axisbelow(True)
    ax.set_xlabel("Chance pairs found / expected")
    pf.shared_legend(fig, ncol=1)
    pf.save(fig, out)


if __name__ == "__main__":
    main(*sys.argv[1:])
