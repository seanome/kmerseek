#!/usr/bin/env python3
"""Chance pairs called at E <= 10 by the plain run E-value and by region_evalue (the run
E-value times the step factor, (1 - Pr(same)) / ln(1 / Pr(same))), for each alphabet and
each way of counting Pr(same), drawn.

    python scripts/plot_run_evalue_step_decoys.py

The run E-value of a run of L agreeing positions falls by a factor of Pr(same) for each
extra position, and L is a whole number. So on average a cut at plain run E-value 10
passes 7.2 chance runs at hp_lehninger2, 6.6 at gbmr4 and 3.3 at protein20, with
Pr(same) from Swiss-Prot's residue frequencies (0.50, 0.41 and 0.060).
`region_evalue` multiplies the run E-value by the step factor when the
region has no Karlin-Altschul E-value, as in this exact search.

The 25 BCL-2-like test proteins are searched against 500 decoys (each protein shuffled
20 times keeping its dipeptide counts), exact search, and each query's own 20 shuffles
are left out. A decoy has no relatives, so every pair is a chance pair, and a calibrated
E-value calls 25 x 480 / 500 x 10 = 240 pairs at E <= 10.

The counts are the ones `region_run_evalue_on_2mer_shuffled_decoys` pins
(src/rust/tests/test_run_evalue.rs); change them here when that test changes.

Writes docs/images/run_evalue_step_bcl2_decoys.{pdf,svg,png}.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pubfig as pf  # noqa: E402

OUT = "docs/images/run_evalue_step_bcl2_decoys"
CALIBRATED = 240
ALPHABETS = ["hp_lehninger2\nk = 15", "gbmr4\nk = 10", "protein20\nk = 5"]
# --pr-same-from value: ([region_run_evalue <= 10], [region_evalue <= 10]), one
# number per alphabet in the order of ALPHABETS.
COUNTS = {
    "protein": ([157, 178, 87], [216, 259, 274]),
    "region (default)": ([107, 141, 66], [156, 195, 106]),
    "region-scaled": ([129, 164, 82], [184, 238, 231]),
    "region-length-scaled": ([110, 150, 81], [157, 209, 210]),
    "region-database": ([114, 165, 83], [158, 225, 213]),
}

# A count this close to the calibrated line would have its label drawn over the line.
NEAR_LINE = 10


def annotate_count(ax, x, value):
    """Write the count to the right of its marker. A count within NEAR_LINE of the
    calibrated line gets its label just below the line (or just above it, for a count
    above 240), so the label does not cover the line."""
    style = {"bbox": {"fc": "white", "ec": "none", "pad": 0.3}, "zorder": 3}
    if abs(value - CALIBRATED) > NEAR_LINE:
        ax.annotate(str(value), (x, value), xytext=(4, 0), textcoords="offset points", va="center", **style)
    elif value <= CALIBRATED:
        ax.annotate(str(value), (x, CALIBRATED), xytext=(4, -2), textcoords="offset points", va="top", **style)
    else:
        ax.annotate(str(value), (x, CALIBRATED), xytext=(4, 2), textcoords="offset points", va="bottom", **style)


# Each alphabet's classes, so the reader can see what "agree" means in each panel.
CLASSES = (
    "Classes of each alphabet\n"
    "hp_lehninger2: AFGILMPVWY | CDEHKNQRST\n"
    "gbmr4: ADKERNTSQ | YFLIVMCWH | G | P\n"
    "protein20: the 20 amino acids"
)


def main():
    pf.use_style()
    fig, grid = pf.figure(pf.TWO_COLUMN_MM, 110, nrows=2, ncols=3, sharey=True)
    axs = grid.flat
    xs = list(range(len(ALPHABETS)))
    for ax, letter, (rule, (plain, step)) in zip(axs, "abcde", COUNTS.items()):
        ax.axhline(CALIBRATED, color="black", ls="--", label="calibrated: 240 pairs", zorder=1)
        for x in xs:
            ax.axvline(x, color=pf.GREY, lw=0.3, zorder=0)
        # Open blue for the plain run E-value, as in plot_pr_same_rules_decoys.py.
        ax.plot(xs, plain, "o", mfc="white", color=pf.OKABE_ITO["blue"], ms=4, label="region_run_evalue (plain run E-value)")
        ax.plot(
            xs,
            step,
            "o",
            color=pf.OKABE_ITO["vermillion"],
            ms=4,
            label="region_evalue = region_run_evalue x (1 - Pr(same)) / ln(1 / Pr(same))",
        )
        for x, n, s in zip(xs, plain, step):
            for value in (n, s):
                annotate_count(ax, x, value)
        ax.set_xticks(xs, ALPHABETS)
        ax.set_xlim(-0.4, len(ALPHABETS) - 0.4)
        ax.set_ylim(0, 300)
        ax.set_title(f"--pr-same-from {rule}", loc="left", pad=2)
        pf.panel_label(ax, letter, dy_pt=10)
    for ax in grid[:, 0]:
        ax.set_ylabel("Chance pairs called at E <= 10\n(25 BCL-2-like proteins x\n480 dipeptide-shuffled decoys)")
    key = grid[1, 2]
    key.axis("off")
    key.text(0, 0.5, CLASSES, va="center", ha="left", transform=key.transAxes)
    pf.shared_legend(fig, ncol=2)
    pf.save(fig, OUT)


if __name__ == "__main__":
    main()
