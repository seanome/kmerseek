#!/usr/bin/env python3
"""Decoy pairs called by the closed-form and the fitted run E-value.

    python scripts/plot_run_evalue_fitted.py

The 25 BCL-2-like test proteins against 500 decoys (each protein shuffled 20 times keeping
its dipeptide counts), leaving out each query's own 20 shuffles: 12,000 query-target
pairs. For each cutoff x, the pairs whose best region has an E-value at or below x,
divided by the number a calibrated E-value gives. Each pair expects x / 500 chance hits,
so 12,000 (1 - e^(-x / 500)) pairs have at least one: 23.98, 237.6 and 2,175.2, written
24, 238 and 2,175, at x = 1, 10 and 100. K_run and r_run are fitted on 100 of the 500
decoys, shuffled once more, so the 25 queries are held out of the fit, each the average
over four placements of the bin edges.

The counts are the ones the test `fitted_run_evalue_on_2mer_shuffled_decoys` pins
(src/rust/tests/test_run_evalue.rs); change them here when that test changes. A run
length is a whole number, so the runs passing a cutoff have E-values from the cutoff
times Pr(same) up to it for the formula, and from the cutoff times Pr(same)^r_run up to it
for the fitted value: a correct E-value lands between its dashed line and 1. Above 1, the
E-values are too small.
"""

import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pubfig as pf  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

CUTOFFS = [1, 10, 100]
N_PAIRS = 25 * 480
# (alphabet, k, Pr(same) counted from, database Pr(same), r_run, closed-form counts,
# fitted counts)
CASES = [
    ("hp_lehninger2", 15, "each region", 0.50, 1.018, [4, 107, 1135], [18, 219, 2091]),
    ("gbmr4", 10, "each region", 0.41, 0.915, [18, 141, 1057], [27, 203, 2005]),
    ("hp_lehninger2", 15, "the two proteins", 0.50, 1.014, [6, 157, 1406], [21, 244, 2052]),
    ("gbmr4", 10, "the two proteins", 0.41, 1.034, [28, 178, 1464], [47, 342, 2422]),
]
CLOSED_FORM = pf.OKABE_ITO["vermillion"]
FITTED = pf.OKABE_ITO["blue"]


def calibrated(cutoff):
    """Pairs a calibrated E-value calls at `cutoff`: each pair expects cutoff / 500 chance hits."""
    return N_PAIRS * (1 - math.exp(-cutoff / 500))


def draw_case(ax, case):
    alphabet, ksize, scope, pr_same, r_run, closed_form, fitted = case
    ax.axhline(1, color="black", zorder=1)
    ax.axhline(pr_same, color=CLOSED_FORM, linestyle="--", zorder=1)
    ax.axhline(pr_same**r_run, color=FITTED, linestyle="--", zorder=1)
    for counts, colour, marker in [(closed_form, CLOSED_FORM, "s"), (fitted, FITTED, "o")]:
        ratios = [c / calibrated(x) for c, x in zip(counts, CUTOFFS)]
        ax.plot(CUTOFFS, ratios, color=colour, marker=marker, zorder=3)
    ax.set_xscale("log")
    ax.set_xticks(CUTOFFS, [str(x) for x in CUTOFFS])
    ax.minorticks_off()
    # Headroom above 2 keeps the panel label clear of gbmr4 from the proteins at E <= 1 (1.96).
    ax.set_ylim(0, 2.5)
    ax.set_xlabel("E-value cutoff")
    ax.text(0.03, 0.97, f"{alphabet}, k = {ksize}\nPr(same) from {scope}",
            transform=ax.transAxes, va="top", fontsize=6)


def legend_handles():
    return [
        Line2D([], [], color="black", label="calibrated: pairs called = pairs expected"),
        Line2D([], [], color=CLOSED_FORM, marker="s", label="region_run_evalue (formula alone)"),
        Line2D([], [], color=FITTED, marker="o", label="region_run_fitted_evalue (fitted on the index)"),
        Line2D([], [], color=CLOSED_FORM, linestyle="--",
               label="lowest a correct region_run_evalue gives: Pr(same)"),
        Line2D([], [], color=FITTED, linestyle="--",
               label="lowest a correct region_run_fitted_evalue gives: Pr(same)^r_run"),
    ]


def main():
    pf.use_style()
    fig, axs = pf.figure(pf.TWO_COLUMN_MM, 62, ncols=4, sharey=True)
    for ax, letter, case in zip(axs, "abcd", CASES):
        draw_case(ax, case)
        pf.panel_label(ax, letter)
    axs[0].set_ylabel("Decoy pairs called / calibrated")
    fig.legend(handles=legend_handles(), loc="outside upper center", ncol=2, frameon=False)
    pf.save(fig, "docs/images/run_evalue_fitted_decoys", formats=("svg", "png"))


if __name__ == "__main__":
    main()
