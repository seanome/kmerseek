#!/usr/bin/env python3
"""Draw found over expected with the fit filter at 1 and at 2 shared k-mers, by query length.

    python plot_fit_filters.py RESULTS --out docs/images/fit_filter_ecoli_random_proteins

RESULTS is the folder fit_filter_tables.py reads. Every query and every database protein is random
(E. coli lengths and residue frequencies), so every pair found is chance and 1 is right.
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pubfig as pf  # noqa: E402
from fit_filter_tables import GROUPS, LIMIT, NAMES, read  # noqa: E402

SEARCH = "ecoli.sub8.random.on.ecoli.random_db.tsv"
KSIZE = {"hp_lehninger2": 15, "gbmr4": 10, "protein20": 5}
CUTOFFS = (10.0, 1.0, 0.1)
# calibration_defaults in src/rust/evalue.rs.
DEFAULT = {"hp_lehninger2": 2, "gbmr4": 2, "protein20": 1}
# Side by side, so neither filter's point hides the other's.
SERIES = (
    (1, "fit counts pairs sharing 1 or more k-mers", "#D55E00", "o", -0.12),
    (2, "fit counts pairs sharing 2 or more k-mers", "#0072B2", "s", 0.12),
)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    pf.use_style()
    fig, axes = pf.figure(
        pf.TWO_COLUMN_MM, 135, nrows=len(CUTOFFS), ncols=len(NAMES), sharey=True
    )
    groups = GROUPS[1:]
    for column, alphabet in enumerate(NAMES):
        for row, cutoff in enumerate(CUTOFFS):
            ax = axes[row][column]
            ax.axhline(1, color="black", lw=0.8, label="right: found = expected")
            ax.axhline(LIMIT, color="#999999", lw=0.8, ls="--", label=f"limit, {LIMIT}")
            for option, label, color, marker, shift in SERIES:
                path = args.results / f"filter{option}" / alphabet / SEARCH
                table = read(path, "all")
                x = [i + shift for i in range(len(groups))]
                y = [table[cutoff, group][2] for group in groups]
                ax.plot(x, y, marker, color=color, ms=4, label=label)
            ax.set_xticks(range(len(groups)), groups)
            if row == 0:
                ax.set_title(
                    f"{NAMES[alphabet]}, k = {KSIZE[alphabet]} (default {DEFAULT[alphabet]})"
                )
            if row == len(CUTOFFS) - 1:
                ax.set_xlabel("query length (aa)")
            if column == 0:
                ax.set_ylabel(f"pairs found / expected\nat E ≤ {cutoff:g}")
    # The panels share one y axis: from below 0, so a point at 0 shows whole, to past the highest.
    top = max(max(line.get_ydata()) for ax in axes.flat for line in ax.get_lines())
    axes[0][0].set_ylim(-0.05, top + 0.1)
    pf.shared_legend(fig, ncol=2)
    pf.save(fig, str(args.out))


if __name__ == "__main__":
    main()
