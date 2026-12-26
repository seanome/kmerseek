#!/usr/bin/env python3
"""Plot how far apart the fits on two halves of the calibration proteins are.

    python scripts/plot_fit_stability.py docs/validation/evalue-fit-stability/fits.tsv \\
        -o docs/images/evalue_fit_halves_ecoli_yeast

Reads the table of `scripts/evalue_check/fit_stability_table.py fits`. One point is one
index: a kmerseek setting, a database and a --ka-seed. Left: r_database of half B against
half A; on the diagonal the halves agree. Right: the two differences the warning tests, with
its limits as dashed lines. An index inside both limits does not warn. Settings must be named
HP, gbmr4 or protein20, and databases as fit_stability_table.py names them.
"""

import argparse
import csv

import pubfig as pf

SETTINGS = {
    "HP": ("HP, k = 15", "blue"),
    "gbmr4": ("gbmr4, k = 10", "orange"),
    "protein20": ("protein20, k = 5", "bluish_green"),
}
MARKERS = {"E. coli": "o", "yeast": "s", "random E. coli": "^"}
MAX_FOLD, MAX_GAP = 1.25, 0.10
LIMIT = {"color": "black", "lw": 0.6, "ls": (0, (4, 3)), "zorder": 1}


def fold(ratio):
    """How many times apart two E-values are, whichever is higher."""
    return max(ratio, 1 / ratio)


def read_fits(path):
    """The rows with both half-fits, their numbers as floats, and the count left out."""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    for row in rows:
        if row["setting"] not in SETTINGS or row["database"] not in MARKERS:
            raise ValueError(f"no mark for {row['setting']} on {row['database']}")
    fitted = [r for r in rows if r["ratio"]]
    for row in fitted:
        for column in ("r_A", "r_B", "ratio", "slope gap"):
            row[column] = float(row[column])
    return fitted, len(rows) - len(fitted)


def draw(rows, colours):
    fig, (left, right) = pf.figure(pf.TWO_COLUMN_MM, 80, ncols=2)
    for database, marker in MARKERS.items():
        for setting, (_, colour) in SETTINGS.items():
            chosen = [
                r for r in rows if (r["setting"], r["database"]) == (setting, database)
            ]
            style = {
                "marker": marker,
                "s": 16,
                "color": colours[colour],
                "edgecolor": "white",
                "linewidth": 0.3,
                "zorder": 3,
            }
            left.scatter(
                [r["r_A"] for r in chosen], [r["r_B"] for r in chosen], **style
            )
            gaps = [r["slope gap"] for r in chosen]
            right.scatter(gaps, [fold(r["ratio"]) for r in chosen], **style)
    values = [r[c] for r in rows for c in ("r_A", "r_B")]
    ends = (min(values) - 0.05, max(values) + 0.05)
    left.plot(ends, ends, color=pf.GREY, lw=0.6, zorder=1)
    for shift in (-MAX_GAP, MAX_GAP):
        left.plot(ends, [e + shift for e in ends], **LIMIT)
    left.set(xlim=ends, ylim=ends, xlabel="Slope of the fit on half A (r_database)")
    left.set(ylabel="Slope of the fit on half B (r_database)", aspect="equal")
    right.axvline(MAX_GAP, **LIMIT)
    right.axhline(MAX_FOLD, **LIMIT)
    right.set_yscale("log")
    top = max(fold(r["ratio"]) for r in rows)
    ticks = [t for t in (1, 1.25, 2, 5, 10, 20, 50, 100, 1000, 10000) if t <= top * 1.3]
    right.set_yticks(ticks, [f"{t:g}" for t in ticks])
    right.minorticks_off()
    right.set(xlim=(0, None), ylim=(0.95, top * 1.3))
    right.set(xlabel="Difference between the two slopes")
    right.set(ylabel="E-values of the two halves,\ntimes apart at E = 1")
    return fig, left, right


def add_legend(fig, ax, colours):
    for name, colour in SETTINGS.values():
        ax.scatter([], [], marker="o", s=16, color=colours[colour], label=name)
    for database, marker in MARKERS.items():
        label = f"{database} database"
        ax.scatter([], [], marker=marker, s=16, color="0.35", label=label)
    ax.plot([], [], color=pf.GREY, lw=0.6, label="halves equal")
    ax.plot([], [], label="limit of the warning", **LIMIT)
    pf.shared_legend(fig, ncol=4)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("fits")
    parser.add_argument("-o", "--output", required=True, help="path without suffix")
    args = parser.parse_args()
    rows, left_out = read_fits(args.fits)
    print(f"{len(rows)} indexes drawn, {left_out} without two half-fits left out")
    pf.use_style()
    fig, left, right = draw(rows, pf.OKABE_ITO)
    add_legend(fig, left, pf.OKABE_ITO)
    for ax, letter in ((left, "a"), (right, "b")):
        pf.panel_label(ax, letter)
    pf.save(fig, args.output)


if __name__ == "__main__":
    main()
