#!/usr/bin/env python3
"""Draw found over promised at E <= 1 for each setting, fitted on 1 and on 2 shared k-mers.

    python plot_min_shared_kmers.py RESULTS \
        --out docs/images/ka_min_shared_kmers_found_over_promised_ecoli_yeast

RESULTS is the folder min_shared_kmers_tables.py reads. Every query is a shuffled or a random
protein, so every pair found is chance and 1 is right. Default index settings only: seed 1,
scaled 1, 200 proteins fitted.
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pubfig as pf  # noqa: E402
from alphabet_order import GROUPS  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from min_shared_kmers_tables import ALL_LENGTHS, fit_of, in_order, read, setting  # noqa: E402

PANELS = (
    ("shuffled E. coli queries,\nE. coli database", "ecoli.sub8.shuffled", "ecoli"),
    ("random queries,\nrandom database", "ecoli.sub8.random", "ecoli.random_db"),
    ("shuffled E. coli queries,\nyeast database", "ecoli.sub8.shuffled", "yeast"),
)
# calibration_defaults in src/rust/evalue.rs: these keep 1, every other alphabet gets 2.
DEFAULT_ONE = ("wwmj5", "funcgroups8")
COLORS = {1: "#D55E00", 2: "#0072B2"}
CUTOFF = 1.0
LIMIT = 1.25
# The rest of src/rust/alphabets.rs's hydrophobic class: the six alphabets agree on AFILMV.
ALSO_HYDROPHOBIC = {
    "hp_kyte_doolittle2": "C",
    "hp_lehninger2": "GPWY",
    "hp_lehninger_c_nonpolar2": "CGPWY",
    "hp_pbotc_1st_ed2": "CPWY",
    "hp_thomas_dill2": "CWY",
    "hp_thomas_dill_no_c2": "WY",
}
TITLE = (
    "kmerseek, by how many k-mers a pair must share to count in the fit\n"
    "hp_ alphabets: AFILMV hydrophobic, DEHKNQRST polar in all six; "
    "the other hydrophobic residues are in brackets"
)


def row_label(alphabet, k):
    others = ALSO_HYDROPHOBIC.get(alphabet)
    return f"{alphabet} ({others}), k = {k}" if others else f"{alphabet}, k = {k}"


def rows_of(folders):
    """(folder to y position, group heading to y position), in Olga's alphabet order."""
    y, rows, headings = 0, {}, {}
    for heading, names in GROUPS:
        group = [f for f in folders if setting(f)[0] in names]
        if not group:
            continue
        headings[heading] = y
        for folder in sorted(group, key=in_order):
            y += 1
            rows[folder] = y
        y += 1.4
    if len(rows) != len(folders):
        raise ValueError("an alphabet has no place in alphabet_order.py")
    return rows, headings


def draw(ax, rows, queries, database):
    for folder, y in rows.items():
        paths = [folder / f"pairs{n}" / f"{queries}.on.{database}.tsv" for n in COLORS]
        if not any(path.exists() for path in paths):
            ax.text(0.5, y, "not run", ha="center", va="center", color="#555555")
            continue
        ratios = [read(path, "all")[CUTOFF, ALL_LENGTHS][3] for path in paths]
        ax.plot(ratios, [y, y], color="#999999", lw=0.8, zorder=1)
        default = 1 if setting(folder)[0] in DEFAULT_ONE else 2
        # 2 is drawn first and larger, so equal values show both marks.
        for n, size in ((2, 6), (1, 3.5)):
            stored = fit_of(folder, f"pairs{n}", database) is not None
            style = {"color": COLORS[n], "ms": size, "ls": "none", "zorder": 4 - n}
            if stored:
                fill = COLORS[n] if n == default else "white"
                ax.plot(ratios[n - 1], y, "o", mfc=fill, **style)
            else:
                ax.plot(ratios[n - 1], y, "x", mew=1.2, **style)


def legend(fig):
    def mark(marker, color, fill, label):
        return Line2D(
            [], [], ls="none", marker=marker, color=color, mfc=fill, label=label, ms=5
        )

    handles = [
        mark("o", COLORS[2], COLORS[2], "fit on pairs sharing at least 2 k-mers"),
        mark("o", COLORS[1], COLORS[1], "fit on pairs sharing at least 1 k-mer"),
        mark("o", "#555555", "#555555", "filled: the default"),
        mark("o", "#555555", "white", "open: not the default"),
        mark("x", "#555555", "none", "no fit could be made: E-value of the exact run"),
        Line2D([], [], color="black", lw=0.8, label="1: found = promised"),
        Line2D([], [], color="black", lw=0.8, ls=(0, (4, 3)), label="1.25: the limit set for this work"),  # fmt: skip
        Line2D([], [], color="#999999", lw=0.8, label="joins the two fits of one row"),
    ]
    fig.legend(
        handles=handles, loc="outside upper center", ncol=4, frameon=False, title=TITLE
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    folders = [
        p
        for p in args.results.iterdir()
        if p.is_dir() and setting(p)[2:] == (1, 1, 200)
    ]
    rows, headings = rows_of(folders)

    pf.use_style()
    fig, axes = pf.figure(pf.TWO_COLUMN_MM, 150, ncols=len(PANELS), sharey=True)
    for ax, (title, queries, database) in zip(axes, PANELS):
        ax.set_title(title)
        ax.axvline(1, color="black", lw=0.8, zorder=0)
        ax.axvline(LIMIT, color="black", lw=0.8, ls=(0, (4, 3)), zorder=0)
        ax.set_yticks(list(rows.values()))
        ax.grid(axis="y", color="#E5E5E5", lw=0.5)
        ax.set_axisbelow(True)
        draw(ax, rows, queries, database)
        ax.set_xlabel("pairs found / pairs promised at E ≤ 1")
        ax.set_xlim(-0.05, 1.35)
    axes[0].set_yticklabels(row_label(a, k) for a, k, *_ in map(setting, rows))
    for heading, y in headings.items():
        axes[0].annotate(heading, (0, y), xytext=(-3, 0), xycoords=("axes fraction", "data"),
                         textcoords="offset points", ha="right", va="center", style="italic",
                         color="#777777", annotation_clip=False)  # fmt: skip
    axes[0].set_ylim(max(rows.values()) + 0.7, -0.7)
    legend(fig)
    pf.save(fig, str(args.out))


if __name__ == "__main__":
    main()
