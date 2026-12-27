#!/usr/bin/env python3
"""Draw found over expected at E <= 10 for the four options of the mask experiment.

    python mask_figure.py ROOT docs/images/mask_before_rule_ecoli_yeast

ROOT is the folder mask_tables.py reads. One panel per alphabet and database, one block of four
rows per query kind. Colour is the rule, a filled mark is a search with the SEG mask. The large
mark is all queries together, the small ones the four query-length groups.
"""

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import matplotlib.pyplot as plt  # noqa: E402
import pubfig as pf  # noqa: E402

from mask_tables import KINDS, LIMIT, read  # noqa: E402

LENGTH_SCALED, SCALED = pf.OKABE_ITO["blue"], pf.OKABE_ITO["vermillion"]
STYLE = {
    "A": (LENGTH_SCALED, False, "A: region-length-scaled (default)"),
    "B": (SCALED, False, "B: region-scaled"),
    "C": (SCALED, True, "C: region-scaled, SEG mask"),
    "D": (LENGTH_SCALED, True, "D: region-length-scaled, SEG mask"),
}
SETTINGS = {
    "gbmr4": "gbmr4, k = 10",
    "hp": "HP (hp_lehninger2), k = 15",
}
SPECIES = {"ecoli": "E. coli", "yeast": "yeast"}
CUTOFF = 10.0


def draw(ax, table, alphabet, database):
    kinds = [kind for db, kind, _, _ in KINDS if db == database]
    ticks = []
    for block, kind in enumerate(kinds):
        for i, (option, (colour, masked, label)) in enumerate(STYLE.items()):
            y = block * 5.5 + i
            cells = {
                key[4]: cell[option][3]
                for key, cell in table.items()
                if key[:4] == (alphabet, database, kind, CUTOFF)
            }
            groups = [ratio for group, ratio in cells.items() if group != "pooled"]
            face = colour if masked else "white"
            spec = ax.get_subplotspec()
            first = block == 0 and spec.is_first_row() and spec.is_first_col()
            ax.plot(
                cells["pooled"], y, "D", ms=4.8, mfc=face, mec=colour, mew=0.9, zorder=2,
                label=label if first else None,
            )  # fmt: skip
            # On top of the large mark, with a white rim where the fill is the same colour.
            rim = "white" if masked else colour
            ax.plot(
                groups,
                [y] * len(groups),
                "o",
                ms=2.6,
                mfc=face,
                mec=rim,
                mew=0.4,
                zorder=3,
            )
        ticks.append(block * 5.5 + 1.5)
    ax.axvline(1, color="black", lw=0.6, zorder=0)
    ax.axvline(LIMIT, color="black", lw=0.6, ls="--", zorder=0)
    ax.set_yticks(ticks, kinds)
    ax.set_ylim(len(kinds) * 5.5 - 1.5, -1)
    ax.set_title(f"{SETTINGS[alphabet]}; database {SPECIES[database]}", fontsize=7)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    table = read(args.root)
    alphabets = [a for a in SETTINGS if any(key[0] == a for key in table)]
    databases = [d for d in SPECIES if any(key[1] == d for key in table)]
    pf.use_style()
    fig, axs = pf.figure(
        pf.TWO_COLUMN_MM, 75 * len(databases), nrows=len(databases),
        ncols=len(alphabets), sharex=True, sharey="row", squeeze=False,
    )  # fmt: skip
    for row, database in zip(axs, databases):
        for ax, alphabet in zip(row, alphabets):
            draw(ax, table, alphabet, database)
    # After every panel: a limit set earlier would hide marks of the panels drawn later.
    axs[0][0].set_xlim(left=0)
    for ax in axs[-1]:
        ax.set_xlabel(
            "pairs found at E ≤ 10 over pairs expected\n"
            "(solid line 1: E-values are right; right of the dashed line, 1.25: too low)"
        )
    # Two grey keys for the size of a mark; the points themselves lie outside the axes.
    for size, shape, label in (
        (4.5, "D", "all queries"),
        (2.2, "o", "one query-length group"),
    ):
        axs[0][0].plot([-9], [0], shape, ms=size, mfc=pf.GREY, mec=pf.GREY, label=label)
    pf.shared_legend(fig, ncol=3)
    pf.save(fig, args.out, formats=("png", "svg"))
    plt.close(fig)


if __name__ == "__main__":
    main()
