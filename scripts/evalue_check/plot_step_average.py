"""Draw found over expected at E <= 1, and the same averaged over one score step.

usage: plot_step_average.py docs/evalue_check OUTPUT_STEM
Reads combined_ecoli.tsv and step_average_ecoli.tsv there. Run with PYTHONPATH=scripts.
"""

import csv
import sys
from pathlib import Path

import pubfig as pf
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, NullLocator
from plot_lambda_rules import row_positions

KINDS = {
    "random on random": ("random proteins", "#0072B2", 0.22),
    "shuffled yeast": ("shuffled yeast proteins", "#D55E00", 0.0),
    "reversed yeast": ("reversed yeast proteins", "#009E73", -0.22),
}
LARGEST = {"mmseqs12", "hsdm17", "wass14", "massspec18", "uniprot18", "protein20"}


def read(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def points(folder):
    """(alphabet, K from, kind, reading at E <= 1, ratio to correct) of every setting drawn.

    The six largest alphabets are drawn without the mask, with both ways of setting K."""
    at_1 = {
        (".".join(r[c] for c in ("alphabet", "lambda_rule", "k_from", "mask")), r["query_kind"]):
            float(r["found_over_expected"])
        for r in read(folder / "combined_ecoli.tsv")
        if (r["cutoff"], r["group"]) == ("1.0", "pooled")
    }
    for row in read(folder / "step_average_ecoli.tsv"):
        alphabet, _, k_from, mask = row["setting"].split(".")
        if alphabet in LARGEST and mask == "masked":
            continue
        kind = row["query_kind"]
        yield alphabet, k_from, kind, at_1[row["setting"], kind], float(row["ratio"])


def main(folder, stem):
    data = list(points(Path(folder)))
    pf.use_style()
    fig, axs = pf.figure(pf.TWO_COLUMN_MM, 105, ncols=2, sharey=True)
    positions = row_positions()
    labels = ("Pairs found over pairs expected at E \u2264 1",
              "Averaged over one score step, over what correct\nE-values give (above 1: E-values too low)")
    for ax, column, label in zip(axs, (3, 4), labels):
        for y in positions.values():
            ax.axhline(y, color="#DDDDDD", lw=0.3, zorder=0)
        ax.axvline(1, color="black", lw=0.8, zorder=1)
        ax.axvline(1.25, color="black", lw=0.5, ls=(0, (3, 2)), zorder=1)
        for point in data:
            _, colour, offset = KINDS[point[2]]
            fill = colour if point[1] == "fitted" else "white"
            ax.plot(max(point[column], 0.05), positions[point[0]] + offset, "o", ms=3, mfc=fill,
                    mec=colour, mew=0.7, clip_on=False, zorder=3)
        ax.set_xscale("log")
        ax.set_xlim(0.05, 4)
        ax.xaxis.set_major_locator(FixedLocator([0.05, 0.1, 0.2, 0.5, 1, 2, 4]))
        ax.set_xticklabels(["\u22640.05", "0.1", "0.2", "0.5", "1", "2", "4"])
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xlabel(label)
    axs[0].set_yticks(list(positions.values()), list(positions))
    axs[0].set_ylim(min(positions.values()) - 0.6, 0.6)
    dot = dict(marker="o", ls="", ms=3)
    keys = [Line2D([], [], color=c, label=name, **dot) for name, c, _ in KINDS.values()]
    keys += [
        Line2D([], [], color="black", label="fitted K", **dot),
        Line2D([], [], mfc="white", mec="black", label="closed-form K", **dot),
        Line2D([], [], color="black", lw=0.8, label="1"),
        Line2D([], [], color="black", lw=0.5, ls=(0, (3, 2)), label="1.25, limit"),
    ]
    fig.legend(handles=keys, loc="outside upper center", ncols=7, frameon=False,
               handletextpad=0.4, columnspacing=1.1)
    for ax, letter in zip(axs, "ab"):
        pf.panel_label(ax, letter)
    pf.save(fig, stem)
    print("points per panel:", len(data))


if __name__ == "__main__":
    main(*sys.argv[1:])
