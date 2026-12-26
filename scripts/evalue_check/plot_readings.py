#!/usr/bin/env python3
"""Every found-over-expected reading per alphabet, before and after, from table1.tsv.

    python plot_readings.py --table table1.tsv --out docs/images/closed_form_k_before_after

One dot is one kind of unrelated query, one E-value cutoff and one query-length group.
"""

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(
    0, str(Path(__file__).resolve().parents[2] / ".agents/skills/publication-figures")
)
import pubfig as pf  # noqa: E402

LIMIT = 1.25
FLOOR = 0.01  # readings below this, 0 included, are drawn here
STYLES = {
    "before (0.6.1)": ("found_over_expected_before", pf.GREY, 0.17),
    "after (this change)": ("found_over_expected_after", pf.OKABE_ITO["blue"], -0.17),
}


def label(alphabet, ksizes):
    return f"{alphabet}, k={ksizes[alphabet]}"


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--table", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    with open(args.table, newline="") as f:
        rows = [r for r in csv.DictReader(f, delimiter="\t") if r["group"] != "pooled"]
    with open(Path(__file__).with_name("alphabets.tsv")) as f:
        ksizes = dict(line.split() for line in f)
    classes = {a: int("".join(filter(str.isdigit, a[-2:]))) for a in ksizes}
    alphabets = sorted({r["setting"] for r in rows}, key=lambda a: (classes[a], a))
    # A gap between alphabets of 2 to 9 classes, 10 to 19, and the 20 amino acids.
    height, at = {}, 0.0
    for previous, alphabet in zip([None, *alphabets], alphabets):
        if previous and classes[previous] // 10 != classes[alphabet] // 10:
            at -= 0.6
        height[alphabet] = at
        at -= 1

    pf.use_style()
    fig, axs = pf.figure(pf.TWO_COLUMN_MM, 105, ncols=2, sharex=True, sharey=True)
    titles = {"ecoli": "E. coli database (chosen on)", "yeast": "Yeast database (checked once)"}
    for ax, letter, (db, title) in zip(axs, "ab", titles.items()):
        ax.axvspan(LIMIT, 20, color=pf.OKABE_ITO["vermillion"], alpha=0.12, lw=0,
                   label="above 1.25: E-values too low")  # fmt: skip
        ax.axvline(1, color="black", lw=0.5, label="1: E-values right")
        for y in height.values():
            ax.axhline(y, color="0.88", lw=0.3, zorder=0)
        n = 0
        for name, (column, colour, shift) in STYLES.items():
            here = [r for r in rows if r["database"] == db]
            x = [max(float(r[column]), FLOOR) for r in here]
            y = [height[r["setting"]] + shift for r in here]
            n = len(x)
            ax.scatter(x, y, s=5, color=colour, alpha=0.55, lw=0, label=name)
        print(f"{db}: {n} readings before and {n} after")
        ax.set_xscale("log")
        ax.set_xlim(0.008, 10)
        ax.set_xticks([FLOOR, 0.05, 0.1, 0.25, 0.5, 1, 2, 5],
                      ["0 to 0.01", "0.05", "0.1", "0.25", "0.5", "1", "2", "5"])  # fmt: skip
        ax.minorticks_off()
        ax.set_yticks(list(height.values()), [label(a, ksizes) for a in height])
        ax.set_xlabel("Unrelated pairs found / pairs the E-values promise")
        ax.text(0.5, 1.01, title, transform=ax.transAxes, ha="center", va="bottom")
        pf.panel_label(ax, letter)
    pf.shared_legend(fig)
    pf.save(fig, args.out)


if __name__ == "__main__":
    main()
