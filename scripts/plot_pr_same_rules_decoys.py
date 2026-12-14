#!/usr/bin/env python3
"""Chance pairs called at a run E-value of 10 under each way of counting Pr(same), drawn.

    python scripts/plot_pr_same_rules_decoys.py

Pr(same) is the chance that one query position and one target position fall in the same
class; `kmerseek search --pr-same-from` chooses what it is counted from. The 25 BCL-2-like
test proteins are searched against 500 decoys (each protein shuffled 20 times keeping its
dipeptide counts), exact search, and each query's own 20 shuffles are left out. A decoy
has no relatives, so every pair is a chance pair, and a calibrated E-value calls
25 x 480 / 500 x 10 = 240 pairs at E <= 10.

The counts are the ones `region_run_evalue_on_2mer_shuffled_decoys` pins
(src/rust/tests/test_run_evalue.rs); change them here when that test changes.

Writes docs/images/pr_same_rules_bcl2_decoys.{pdf,svg,png}.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pubfig as pf  # noqa: E402

OUT = "docs/images/pr_same_rules_bcl2_decoys"
CALIBRATED = 240
# --pr-same-from rule: tick label, the rule itself broken at its hyphens (and the default
# marked on a second line), so that five labels fit side by side in one of the three panels
# of a 183 mm figure at the style's 6 pt tick size.
RULES = {
    "pair": "pair",
    "region": "region",
    "region-scaled": "region-\nscaled",
    "region-length-scaled": "region-\nlength-\nscaled\n(default)",
    "region-database": "region-\ndatabase",
}
# alphabet and k: {rule: (run E-value <= 10, mid-p run E-value <= 10)}
COUNTS = {
    "hp_lehninger2, k = 15 (2 classes)": {
        "pair": (157, 207),
        "region": (107, 153),
        "region-scaled": (129, 177),
        "region-length-scaled": (110, 154),
        "region-database": (114, 154),
    },
    "gbmr4, k = 10 (4 classes)": {
        "pair": (178, 246),
        "region": (141, 177),
        "region-scaled": (164, 221),
        "region-length-scaled": (150, 193),
        "region-database": (165, 217),
    },
    "protein20, k = 5 (20 amino acids)": {
        "pair": (87, 125),
        "region": (66, 89),
        "region-scaled": (82, 115),
        "region-length-scaled": (81, 106),
        "region-database": (83, 95),
    },
}


def main():
    pf.use_style()
    fig, axs = pf.figure(pf.TWO_COLUMN_MM, 70, ncols=3, sharey=True)
    xs = range(len(RULES))
    for ax, letter, (title, counts) in zip(axs, "abc", COUNTS.items()):
        ax.axhline(CALIBRATED, color="black", ls="--", label="calibrated: 240 pairs")
        for x in xs:
            ax.axvline(x, color=pf.GREY, lw=0.3, zorder=0)
        run = [counts[rule][0] for rule in RULES]
        midp = [counts[rule][1] for rule in RULES]
        ax.plot(xs, run, "o", mfc="white", color=pf.OKABE_ITO["blue"], ms=4, label="run E-value")
        ax.plot(
            xs,
            midp,
            "o",
            color=pf.OKABE_ITO["blue"],
            ms=4,
            label="run E-value at mid-p (halfway to a run one position longer)",
        )
        for x, n, m in zip(xs, run, midp):
            ax.annotate(str(n), (x, n), xytext=(3, -8), textcoords="offset points")
            # A label within 30 pairs of the calibrated line goes on the side of the dot
            # away from it, so the dashed line never runs through or touches the number.
            if m >= CALIBRATED:
                ax.annotate(str(m), (x, m), xytext=(4, 2), textcoords="offset points", va="bottom")
            elif m > CALIBRATED - 30:
                ax.annotate(str(m), (x, m), xytext=(4, -2), textcoords="offset points", va="top")
            else:
                ax.annotate(str(m), (x, m), xytext=(3, 2), textcoords="offset points")
        ax.set_xticks(list(xs), list(RULES.values()))
        ax.set_xlim(-0.5, len(RULES) - 0.4)
        ax.set_ylim(0, 285)
        ax.set_title(title, loc="left", pad=2)
        pf.panel_label(ax, letter, dy_pt=10)
    axs[0].set_ylabel("Chance pairs called at E <= 10\n(25 queries x 480 decoys)")
    axs[1].set_xlabel("--pr-same-from rule")
    pf.shared_legend(fig, ncol=3)
    pf.save(fig, OUT)


if __name__ == "__main__":
    main()
