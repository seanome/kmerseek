#!/usr/bin/env python3
"""Decoy pairs called by the closed-form and the fitted run E-value.

    python scripts/plot_run_evalue_fitted.py

The 25 BCL-2-like test proteins against 500 decoys (each protein shuffled 20 times keeping
its dipeptide counts), leaving out each query's own 20 shuffles. For each cutoff x, the
query-target pairs whose best region has an E-value at or below x, divided by the number a
calibrated E-value gives: 12,000 (1 - e^(-0.96 x / 480)), which is 24, 240 and 2,175 at
x = 1, 10 and 100. K_run and r_run are fitted on 100 of the 500 decoys, shuffled once
more, so the 25 queries are held out of the fit.

The counts are the ones the test `fitted_run_evalue_on_2mer_shuffled_decoys` pins
(src/rust/tests/test_run_evalue.rs); change them here when that test changes. A run
length is a whole number, so the runs passing a cutoff have E-values from the cutoff
times Pr(same) up to the cutoff: a correct E-value lands in the shaded band.
"""

import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pubfig as pf  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

CUTOFFS = [1, 10, 100]
N_PAIRS = 25 * 480
# (alphabet, k, Pr(same) counted from, database Pr(same), closed-form counts, fitted counts)
CASES = [
    ("hp_lehninger2", 15, "each region", 0.50, [4, 107, 1135], [9, 154, 1344]),
    ("gbmr4", 10, "each region", 0.41, [18, 141, 1057], [17, 152, 1372]),
    ("hp_lehninger2", 15, "the two proteins", 0.50, [6, 157, 1406], [6, 181, 1545]),
    ("gbmr4", 10, "the two proteins", 0.41, [28, 178, 1464], [36, 224, 1678]),
]
CLOSED_FORM = pf.OKABE_ITO["vermillion"]
FITTED = pf.OKABE_ITO["blue"]
BAND = "#dddddd"


def calibrated(cutoff):
    """Pairs a calibrated E-value calls at `cutoff`: 0.96 x chance hits per query on 480 decoys."""
    return N_PAIRS * (1 - math.exp(-0.96 * cutoff / 480))


def draw_case(ax, case):
    alphabet, ksize, scope, pr_same, closed_form, fitted = case
    ax.axhspan(pr_same, 1, color=BAND, zorder=0)
    ax.axhline(1, color="black", zorder=1)
    for counts, colour, marker in [(closed_form, CLOSED_FORM, "s"), (fitted, FITTED, "o")]:
        ratios = [c / calibrated(x) for c, x in zip(counts, CUTOFFS)]
        ax.plot(CUTOFFS, ratios, color=colour, marker=marker, zorder=3)
    ax.set_xscale("log")
    ax.set_xticks(CUTOFFS, [str(x) for x in CUTOFFS])
    ax.minorticks_off()
    ax.set_ylim(0, 2)
    ax.set_xlabel("E-value cutoff")
    ax.text(0.03, 0.97, f"{alphabet}, k = {ksize}\nPr(same) from {scope}",
            transform=ax.transAxes, va="top", fontsize=6)


def legend_handles():
    return [
        Line2D([], [], color="black", label="calibrated: pairs called = pairs expected"),
        Patch(color=BAND, label="where a correct E-value lands (run lengths are whole numbers)"),
        Line2D([], [], color=CLOSED_FORM, marker="s", label="region_run_evalue (formula alone)"),
        Line2D([], [], color=FITTED, marker="o", label="region_run_fitted_evalue (fitted on the index)"),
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
