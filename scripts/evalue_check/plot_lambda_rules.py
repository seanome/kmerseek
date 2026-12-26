"""Draw found over expected at E <= 10 for every alphabet, lambda rule and way of setting K.

usage: plot_lambda_rules.py docs/evalue_check/lambda_rules_ecoli.tsv OUTPUT_STEM
Run with PYTHONPATH=scripts, where pubfig.py and nature.mplstyle are.
"""

import csv
import sys

import pubfig as pf
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, NullLocator

# Grouped by the number of letters: two, 4 to 8, 12 to 18, 20.
GROUPS = [
    ["hp_lehninger2"],
    ["polarity4", "gbmr4", "aro_hyd_chg_pol4", "aro_hyd_arg_chg_pol5", "wwmj5"]
    + ["dayhoff6", "funcgroups8"],
    ["mmseqs12", "sdm12", "wass14", "hsdm17", "massspec18", "uniprot18"],
    ["protein20"],
]
RULES = {
    "region-length-scaled": ("#0072B2", 0.26),
    "region-scaled": ("#D55E00", 0.0),
    "region-database": ("#009E73", -0.26),
}
PANELS = {
    "shuffled yeast": "shuffled yeast proteins",
    "real yeast, other pairs": "real, unannotated,\nnot both membrane",
    "real yeast, membrane pairs": "real, unannotated,\nboth membrane",
}
FLOOR = 0.01  # readings below this are drawn on the left edge


def row_positions():
    """Height of each alphabet, with a gap between size groups."""
    positions, y = {}, 0.0
    for group in GROUPS:
        for alphabet in group:
            positions[alphabet] = y
            y -= 1
        y -= 0.6
    return positions


def draw(ax, rows, kind, positions):
    for y in positions.values():
        ax.axhline(y, color="#DDDDDD", lw=0.3, zorder=0)
    ax.axvline(1, color="black", lw=0.8, zorder=1)
    ax.axvline(1.25, color="black", lw=0.5, ls=(0, (3, 2)), zorder=1)
    count = 0
    for row in rows:
        if (row["query_kind"], row["cutoff"], row["group"]) != (kind, "10.0", "pooled"):
            continue
        colour, offset = RULES[row["lambda_rule"]]
        x = max(float(row["found_over_expected"]), FLOOR)
        fill = colour if row["k_from"] == "fitted" else "white"
        y = positions[row["alphabet"]] + offset
        ax.plot(x, y, "o", ms=3, mfc=fill, mec=colour, mew=0.7, clip_on=False, zorder=3)
        count += 1
    ax.set_xscale("log")
    ax.set_xlim(FLOOR, 8)
    ax.xaxis.set_major_locator(FixedLocator([0.01, 0.1, 0.5, 1, 2, 5]))
    ax.set_xticklabels(["\u22640.01", "0.1", "0.5", "1", "2", "5"])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlabel(PANELS[kind])
    return count


def main(table, stem):
    with open(table) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    pf.use_style()
    fig, axs = pf.figure(pf.TWO_COLUMN_MM, 118, ncols=3, sharey=True)
    positions = row_positions()
    counts = [draw(ax, rows, kind, positions) for ax, kind in zip(axs, PANELS)]
    axs[0].set_yticks(list(positions.values()), list(positions))
    axs[0].set_ylim(min(positions.values()) - 0.6, 0.6)
    keys = [Line2D([], [], marker="o", ls="", ms=3, color=c, label=r) for r, (c, _) in RULES.items()]
    keys += [
        Line2D([], [], marker="o", ls="", ms=3, color="black", label="fitted K"),
        Line2D([], [], marker="o", ls="", ms=3, mfc="white", mec="black", label="closed-form K"),
        Line2D([], [], color="black", lw=0.8, label="1, right"),
        Line2D([], [], color="black", lw=0.5, ls=(0, (3, 2)), label="1.25, limit"),
    ]
    fig.legend(handles=keys, loc="outside upper center", ncols=7, frameon=False,
               handletextpad=0.4, columnspacing=1.1)
    fig.supxlabel("Pairs found over pairs expected at E \u2264 10, on E. coli", fontsize=7)
    for ax, letter in zip(axs, "abc"):
        pf.panel_label(ax, letter)
    pf.save(fig, stem)
    print("points per panel:", counts)


if __name__ == "__main__":
    main(*sys.argv[1:])
