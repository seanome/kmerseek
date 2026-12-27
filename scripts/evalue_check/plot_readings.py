#!/usr/bin/env python3
"""Every found-over-expected reading per alphabet, with the fitted line and with the closed form.

    python plot_readings.py --table docs/validation/closed_form_k/why.tsv \\
        --out docs/images/closed_form_k_found_over_expected_ecoli_yeast

One dot is one kind of unrelated query, one E-value cutoff and one query-length group. The
constants an alphabet uses by default are drawn full, the other ones pale. Where no line could be
fitted, `--ka-constants fitted` leaves regions as exact runs: crosses, in the line's row.
"""

import argparse
import csv
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
import pubfig as pf  # noqa: E402
from make_tables import LIMIT  # noqa: E402
from matplotlib.colors import to_rgb  # noqa: E402

FLOOR = 0.01  # readings below this, 0 included, are drawn here
# option: name, colour, place above or below the alphabet's line
STYLES = {
    "fitted": ("fitted line", pf.OKABE_ITO["vermillion"], 0.2),
    "closed-form": ("closed form", pf.OKABE_ITO["blue"], -0.2),
}
NO_LINE = "exact runs, no line"  # in the column scored_with
TITLES = {"ecoli": "E. coli database", "yeast": "Yeast database"}


def classes(setting):
    """Number of residue classes, the number an alphabet's name ends in."""
    return int(re.search(r"(\d+)(_k\d+)?$", setting)[1])


def ksize(setting):
    """The k-mer size in a setting's name, for the order; 99 for the size in alphabets.tsv."""
    named = re.search(r"_k(\d+)$", setting)
    return int(named[1]) if named else 99


def pale(colour):
    """A solid tint, so that dots on top of each other do not add up to the full colour."""
    return tuple(1 - 0.28 * (1 - c) for c in to_rgb(colour))


def size_group(setting):
    """0 for 2 or 3 classes, 1 for 4 to 9, 2 for 10 to 19, 3 for the 20 amino acids."""
    return sum(classes(setting) >= first for first in (4, 10, 20))


def heights(settings):
    """Height of each setting's line, with a gap between groups of alphabet sizes."""
    at, out, previous = 0.0, {}, None
    for setting in sorted(settings, key=lambda s: (classes(s), re.sub(r"_k\d+$", "", s), ksize(s))):
        if previous and size_group(previous) != size_group(setting):
            at -= 0.6
        out[setting], previous = at, setting
        at -= 1
    return out


def draw(ax, rows, height):
    ax.axvspan(LIMIT, 20, color="0.92", lw=0, zorder=0,
               label=f"above {LIMIT}: E-values too low")  # fmt: skip
    ax.axvline(1, color="black", lw=0.5, label="1: E-values right")
    for y in height.values():
        ax.axhline(y, color="0.88", lw=0.3, zorder=0)
    for chosen, note in (("no", "not used"), ("yes", "used by default")):
        for option, (name, colour, shift) in STYLES.items():
            here = [r for r in rows if (r["option"], r["chosen"]) == (option, chosen)
                    and r["scored_with"] != NO_LINE]
            ax.scatter(
                [max(float(r["found_over_expected"]), FLOOR) for r in here],
                [height[r["setting"]] + shift for r in here],
                s=5, color=colour if chosen == "yes" else pale(colour), lw=0, label=f"{name}, {note}",
            )  # fmt: skip
    here = [r for r in rows if r["scored_with"] == NO_LINE]
    ax.scatter(
        [max(float(r["found_over_expected"]), FLOOR) for r in here],
        [height[r["setting"]] + STYLES["fitted"][2] for r in here],
        s=6, marker="x", color="0.35", lw=0.5, label="no line could be fitted: exact runs",
    )  # fmt: skip


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--table", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    with open(args.table, newline="") as f:
        rows = [r for r in csv.DictReader(f, delimiter="\t") if r["group"] != "pooled"]
    height = heights({r["setting"] for r in rows})
    names = {r["setting"]: f"{re.sub(r'_k[0-9]+$', '', r['setting'])}, k={r['k']}" for r in rows}

    pf.use_style()
    fig, axs = pf.figure(pf.TWO_COLUMN_MM, 125, ncols=2, sharex=True, sharey=True)
    for ax, letter, (db, title) in zip(axs, "ab", TITLES.items()):
        here = [r for r in rows if r["database"] == db]
        draw(ax, here, height)
        print(f"{db}: {len(here)} readings")
        ax.set_xscale("log")
        ax.set_xlim(0.008, 10)
        ax.set_xticks([FLOOR, 0.05, 0.1, 0.25, 0.5, 1, 2, 5],
                      ["0 to 0.01", "0.05", "0.1", "0.25", "0.5", "1", "2", "5"])  # fmt: skip
        ax.minorticks_off()
        ax.set_yticks(list(height.values()), [names[s] for s in height])
        ax.set_xlabel("Unrelated pairs found / pairs the E-values promise")
        ax.text(0.5, 1.01, title, transform=ax.transAxes, ha="center", va="bottom")
        pf.panel_label(ax, letter)
    pf.shared_legend(fig, ncol=3)
    pf.save(fig, args.out)


if __name__ == "__main__":
    main()
