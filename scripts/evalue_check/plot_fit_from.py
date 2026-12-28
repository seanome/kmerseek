"""Draw readings with and without --ka-fit-from seed, one row per query set.

usage: plot_fit_from.py BEFORE.tsv AFTER.tsv SETTING TITLE OUT_WITHOUT_SUFFIX
Uses the matplotlib style in the folder named by PUBFIG (nature.mplstyle and pubfig.py).
"""

import csv
import os
import sys

sys.path.insert(0, os.environ["PUBFIG"])
import pubfig as pf  # noqa: E402

KINDS = ("shuffled E. coli", "shuffled yeast", "reversed yeast", "random on random")
COLOURS = {"before": "#999999", "after": "#0072B2"}
NAMES = {"before": "default (every score)", "after": "--ka-fit-from seed (one full matching k-mer)"}
FLOOR = 0.0001  # where a reading of 0 is drawn


def readings(path, setting):
    with open(path) as handle:
        rows = [r for r in csv.DictReader(handle, delimiter="\t") if r["setting"] == setting]
    return {(r["query_kind"], r["range"], r["group"]): float(r["reading"]) for r in rows}


def main(before, after, setting, title, out):
    sides = {"before": readings(before, setting), "after": readings(after, setting)}
    pf.use_style()
    fig, axs = pf.figure(pf.TWO_COLUMN_MM, 62, ncols=2)
    for ax, name, label in zip(axs, ("above 1", "below 1"), ("E-values above 1", "E-values below 1")):
        ax.axvspan(1 / 1.25, 1.25, color="#cfe6dc", zorder=0, lw=0,
                   label="within 1.25 times of 1, the right value")
        ax.axvline(1, color="black", lw=0.5, zorder=1)
        for y, kind in enumerate(KINDS):
            for side, dy in (("before", -0.15), ("after", 0.15)):
                for (k, r, group), value in sides[side].items():
                    if (k, r) != (kind, name):
                        continue
                    pooled = group == "pooled"
                    ax.plot(max(value, FLOOR), y + dy, "o", color=COLOURS[side],
                            ms=5 if pooled else 2.5, alpha=1 if pooled else 0.55, mew=0,
                            label=NAMES[side] if pooled and y == 0 else None)  # fmt: skip
        ax.set_xscale("log")
        ax.set_xlim(FLOOR / 1.4, 3)
        ax.set_xticks([FLOOR, 0.001, 0.01, 0.1, 1], ["0", "0.001", "0.01", "0.1", "1"])
        ax.minorticks_off()
        ax.set_yticks(range(len(KINDS)), KINDS)
        ax.set_ylim(len(KINDS) - 0.5, -0.5)
        ax.set_xlabel(f"Pairs found / expected, {label}")
    axs[0].plot([], [], "o", color="#444444", ms=2.5, alpha=0.55, mew=0,
                label="small: one query-length group; large: all queries")  # fmt: skip
    axs[1].set_yticklabels([])
    pf.shared_legend(fig)
    axs[0].set_title(title, loc="left", fontsize=6)
    for ax, letter in zip(axs, "ab"):
        pf.panel_label(ax, letter)
    pf.save(fig, out)


if __name__ == "__main__":
    main(*sys.argv[1:])
