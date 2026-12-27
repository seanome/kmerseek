#!/usr/bin/env python3
"""Draw found over expected at E <= 10 and E <= 0.1 for the four options of the mask experiment.

    python mask_figure.py ROOT docs/images/mask_before_rule_ecoli_yeast

ROOT is the folder or the table that mask_tables.py reads. One row of panels per database, one
column per alphabet and cutoff, one block of four rows per query kind. Colour is the rule, a filled
mark is a search with the SEG mask. The large mark is all queries together, the small ones the four
query-length groups.
"""

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import matplotlib.pyplot as plt  # noqa: E402
import pubfig as pf  # noqa: E402

from mask_tables import KINDS, LIMIT, NAMES, SPECIES, read  # noqa: E402

LENGTH_SCALED, SCALED = pf.OKABE_ITO["blue"], pf.OKABE_ITO["vermillion"]
STYLE = {
    "A": (LENGTH_SCALED, False),
    "B": (SCALED, False),
    "C": (SCALED, True),
    "D": (LENGTH_SCALED, True),
}
SETTINGS = {
    "gbmr4": "gbmr4, k = 10",
    "hp": "hp_lehninger2, k = 15",
}
# Both ends of the range: most pairs, and where all of gbmr4's masked readings above 1.25 are.
CUTOFFS = (10.0, 0.1)


def draw(ax, table, alphabet, database, cutoff):
    """Draw one panel and return its highest reading."""
    kinds = [kind for db, kind, _, _ in KINDS if db == database]
    ticks, highest = [], 0.0
    for block, kind in enumerate(kinds):
        for i, (option, (colour, masked)) in enumerate(STYLE.items()):
            y = block * 5.5 + i
            cells = {
                key[4]: cell[option][3]
                for key, cell in table.items()
                if key[:4] == (alphabet, database, kind, cutoff)
            }
            highest = max(highest, *cells.values())
            groups = [ratio for group, ratio in cells.items() if group != "pooled"]
            face = colour if masked else "white"
            ax.plot(
                cells["pooled"], y, "D", ms=4.2, mfc=face, mec=colour, mew=0.8, zorder=2
            )
            # On top of the large mark, with a white rim where the fill is the same colour.
            rim = "white" if masked else colour
            ax.plot(
                groups,
                [y] * len(groups),
                "o",
                ms=2.4,
                mfc=face,
                mec=rim,
                mew=0.4,
                zorder=3,
                clip_on=False,
            )
        ticks.append(block * 5.5 + 1.5)
    ax.axvline(1, color="black", lw=0.6, zorder=0)
    ax.axvline(LIMIT, color="black", lw=0.6, ls="--", zorder=0)
    ax.set_yticks(ticks, [kind.replace(", ", ",\n") for kind in kinds])
    ax.set_ylim(len(kinds) * 5.5 - 1.5, -1)
    ax.set_title(
        f"{SETTINGS[alphabet]}\n{SPECIES[database]} database, E ≤ {cutoff:g}",
        fontsize=7,
    )
    return highest


def legend_marks(ax):
    """Marks for the legend only, outside the axes."""
    for option, (colour, masked) in STYLE.items():
        face = colour if masked else "white"
        ax.plot(
            [-9], [0], "D", ms=4.2, mfc=face, mec=colour, mew=0.8, label=NAMES[option]
        )
    ax.plot([-9], [0], "D", ms=4.2, mfc=pf.GREY, mec=pf.GREY, label="all queries")
    ax.plot(
        [-9], [0], "o", ms=2.4, mfc=pf.GREY, mec=pf.GREY, label="one query-length group"
    )
    ax.plot([-9, -8], [0, 0], color="black", lw=0.6, label="1: E-values are right")
    label = "1.25: the limit; right of it, E-values are too low"
    ax.plot([-9, -8], [0, 0], color="black", lw=0.6, ls="--", label=label)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    table = read(args.root)
    columns = [
        (a, c) for a in SETTINGS if any(key[0] == a for key in table) for c in CUTOFFS
    ]
    databases = [d for d in SPECIES if any(key[1] == d for key in table)]
    pf.use_style()
    fig, axs = pf.figure(
        pf.TWO_COLUMN_MM, 78 * len(databases), nrows=len(databases),
        ncols=len(columns), sharey="row", squeeze=False,
    )  # fmt: skip
    highest = dict.fromkeys(CUTOFFS, 0.0)
    for row, database in zip(axs, databases):
        for ax, (alphabet, cutoff) in zip(row, columns):
            found = draw(ax, table, alphabet, database, cutoff)
            highest[cutoff] = max(highest[cutoff], found)
    # After every panel, one range per cutoff: a limit set earlier would hide later marks.
    for row in axs:
        for ax, (_, cutoff) in zip(row, columns):
            ax.set_xlim(0, highest[cutoff] * 1.05)
    legend_marks(axs[0][0])
    fig.supxlabel("pairs found over pairs expected", fontsize=7)
    pf.shared_legend(fig, ncol=4)
    pf.save(fig, args.out, formats=("png", "svg"))
    plt.close(fig)


if __name__ == "__main__":
    main()
