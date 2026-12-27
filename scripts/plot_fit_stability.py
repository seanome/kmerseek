#!/usr/bin/env python3
"""Plot the E-value fit of each index beside the fits on its two halves.

    python scripts/plot_fit_stability.py docs/validation/evalue-fit-stability/fits.tsv \\
        -o docs/images/evalue_fit_halves_ecoli_yeast

Reads the table of `scripts/evalue_check/fit_stability_table.py fits`. One row is one index:
a kmerseek setting, a database and a draw of 200 proteins (its --ka-seed). Left: r_database, the slope of the fit, from
all calibration proteins and from each half. Right: how many times apart the E-values of the
two halves are at E = 1, and whether the index warned. It warns past the dashed line, or when
the two slopes are more than 0.10 apart. Settings must be named HP, gbmr4 or protein20, and
databases as fit_stability_table.py names them.
"""

import argparse
import csv

import pubfig as pf

SETTINGS = {
    "protein20": "protein20, k = 5",
    "gbmr4": "gbmr4, k = 10",
    "HP": "HP, k = 15",
}
DATABASES = {
    "E. coli": "E. coli",
    "yeast": "yeast",
    "random E. coli": "random proteins",
}
MAX_FOLD = 1.25
FULL, HALF, WARNS = "blue", "orange", "vermillion"
NUMBERS = ("r_database", "r_A", "r_B", "ratio")


def fold(ratio):
    """How many times apart two E-values are, whichever is higher."""
    return max(ratio, 1 / ratio)


def outside_halves(row):
    """Whether the slope from all proteins is lower or higher than both halves' slopes."""
    low, high = sorted((row["r_A"], row["r_B"]))
    return not low <= row["r_database"] <= high


def read_fits(path):
    """The rows with both half-fits, their numbers as floats, and the count left out."""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    for row in rows:
        if row["setting"] not in SETTINGS or row["database"] not in DATABASES:
            raise ValueError(f"no place for {row['setting']} on {row['database']}")
    fitted = [r for r in rows if r["ratio"]]
    for row in fitted:
        for column in NUMBERS:
            row[column] = float(row[column])
    return fitted, len(rows) - len(fitted)


def heights(rows):
    """The height of each row: a gap between databases, a wider one between settings."""
    ys, y, last = [], 0.0, None
    for row in rows:
        group = (row["setting"], row["database"])
        if last and group != last:
            y += 0.8 if group[0] == last[0] else 2.2
        ys.append(y)
        y, last = y + 1, group
    return ys


def draw_slopes(ax, rows, ys, colours):
    halves = [[r["r_A"] for r in rows], [r["r_B"] for r in rows]]
    ax.hlines(ys, *halves, color=colours[HALF], lw=1, zorder=2)
    style = {"s": 14, "facecolor": "white", "edgecolor": colours[HALF], "zorder": 3}
    ax.scatter(halves[0], ys, label="slope from each half of the proteins", **style)
    ax.scatter(halves[1], ys, **style)
    slopes = [r["r_database"] for r in rows]
    label = "slope from all proteins, which the E-values use"
    ax.scatter(slopes, ys, marker="D", s=11, color=colours[FULL], zorder=4, label=label)
    ax.set_xlabel("Slope of the E-value fit (r_database)")


def draw_folds(ax, rows, ys, colours):
    marks = {
        "yes": {"marker": "^", "color": colours[WARNS], "label": "index warned"},
        "no": {"marker": "s", "color": "0.45", "label": "no warning"},
    }
    for verdict, mark in marks.items():
        chosen = [
            (fold(r["ratio"]), y) for r, y in zip(rows, ys) if r["warning"] == verdict
        ]
        ax.scatter(
            [x for x, _ in chosen], [y for _, y in chosen], s=14, zorder=3, **mark
        )
    dashed = {"color": "black", "lw": 0.6, "ls": (0, (4, 3)), "zorder": 1}
    ax.axvline(MAX_FOLD, label="limit, 1.25 times apart", **dashed)
    top = max(fold(r["ratio"]) for r in rows)
    ax.set_xscale("log")
    ticks = [t for t in (1, 2, 5, 10, 100, 1000, 10000) if t <= top * 1.3]
    ax.set_xticks(ticks, [f"{t:g}" for t in ticks])
    ax.minorticks_off()
    ax.set(xlim=(0.93, top * 1.4))
    ax.set_xlabel("E-values from the two halves, times apart at E = 1")


def label_rows(ax, rows, ys):
    ax.set_yticks(ys, [f"draw {r['seed']}" for r in rows])
    for setting, setting_name in SETTINGS.items():
        for database, database_name in DATABASES.items():
            group = [
                y
                for r, y in zip(rows, ys)
                if (r["setting"], r["database"]) == (setting, database)
            ]
            if group:
                middle = sum(group) / len(group)
                text = f"{setting_name}\n{database_name}"
                ax.annotate(
                    text,
                    (0, middle),
                    xycoords=("axes fraction", "data"),
                    xytext=(-30, 0),
                    textcoords="offset points",
                    ha="right",
                    va="center",
                )


def draw(rows, colours):
    fig, (left, right) = pf.figure(pf.TWO_COLUMN_MM, 150, ncols=2, sharey=True)
    ys = heights(rows)
    draw_slopes(left, rows, ys, colours)
    draw_folds(right, rows, ys, colours)
    label_rows(left, rows, ys)
    left.set_ylim(max(ys) + 1, -1)
    for ax in (left, right):
        ax.hlines(
            ys, 0, 1, transform=ax.get_yaxis_transform(), color="0.88", lw=0.3, zorder=0
        )
    return fig, left, right


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("fits")
    parser.add_argument("-o", "--output", required=True, help="path without suffix")
    args = parser.parse_args()
    rows, left_out = read_fits(args.fits)
    print(f"{len(rows)} indexes drawn, {left_out} without two half-fits left out")
    outside = [r for r in rows if outside_halves(r)]
    silent = [r for r in outside if r["warning"] == "no"]
    print(
        f"{len(outside)} full slopes outside both halves, {len(silent)} of them unwarned"
    )
    pf.use_style()
    fig, left, right = draw(rows, pf.OKABE_ITO)
    pf.shared_legend(fig, ncol=3)
    for ax, letter in ((left, "a"), (right, "b")):
        pf.panel_label(ax, letter)
    pf.save(fig, args.output)


if __name__ == "__main__":
    main()
