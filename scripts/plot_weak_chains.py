#!/usr/bin/env python3
"""Every chain in the release 0.6.1 check at gap 100, shift 50 (job 56744192): its summed
score against the E-value written for it. The summed score adds each region's lambda S - ln(K m
n_t): its score in nats (natural-log units) less the size of the search. The two lines are the
E-value of a two-member chain from the formula kmerseek uses and from the true chance (random
draws in which both regions score above 0, as `chain_regions` requires), over the 525
targets. Left of
a summed score of 1 the formula's E-value falls as the chain gets weaker; no chain there
reaches E <= 10. The shuffle pairs that only chaining keeps at E <= 10 all have summed
scores near 5 or more, where the two lines agree.

The axes stop at a summed score of 14 and an E-value of 0.001. Five chains lie beyond both and
are not drawn, though the panel counts include them: 1 of 159 for hp_lehninger2 and 4 of 51 for
protein20. None of them keeps a shuffle pair that only chaining keeps.

    python scripts/plot_weak_chains.py docs/release-0.6.1/check_56839666_chains.tsv \\
        docs/images/release_0_6_1_check_chain_scores_25_bcl2
"""

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import polars as pl

import pubfig as pf
from check_weak_chains import chain_sums

ALPHABET = {
    "hp_lehninger2": "hp_lehninger2 k15",
    "gbmr4": "gbmr4 k10",
    "protein20": "protein20 k5",
}
N_TARGETS = 525
EXTRA = pf.OKABE_ITO["vermillion"]
TRUE_LINE = "black"
FORMULA_LINE = pf.OKABE_ITO["reddish_purple"]


def curves(rng):
    """E-value of a two-member chain against its summed score: formula and true chance."""
    t = np.linspace(0.01, 14, 400)
    formula = np.exp(-t) * t / 2 * N_TARGETS
    sums = chain_sums(2, rng)
    true = (1 - np.searchsorted(sums, t) / len(sums)) * N_TARGETS
    return t, formula, true


def main(chains_tsv, out):
    df = pl.read_csv(chains_tsv, separator="\t").filter(pl.col("mode") == "chain100")
    t, formula, true = curves(np.random.default_rng(1))
    pf.use_style()
    fig, axs = pf.figure(pf.TWO_COLUMN_MM, 70, ncols=3, sharex=True, sharey=True)
    for ax, (alphabet, title) in zip(axs, ALPHABET.items()):
        sub = df.filter(pl.col("alphabet") == alphabet)
        ax.axvspan(0, 1, color="#dddddd", lw=0, zorder=0)
        ax.axvspan(1, 2, color="#f2f2f2", lw=0, zorder=0)
        ax.axhline(10, color="black", lw=0.5, ls=":", zorder=1)
        ax.plot(t, true, color=TRUE_LINE, lw=1, zorder=2)
        ax.plot(t, formula, color=FORMULA_LINE, lw=1, ls="--", zorder=3)
        for members, filled in ((2, True), (3, False)):
            for extra in (False, True):
                grp = sub.filter(
                    (
                        pl.col("region_n_chained") >= 3
                        if members == 3
                        else pl.col("region_n_chained") == 2
                    )
                    & (pl.col("only_chaining_keeps") == extra)
                )
                colour = EXTRA if extra else pf.GREY
                ax.scatter(
                    grp["t"],
                    grp["region_evalue"],
                    s=10 if extra else 6,
                    marker="o",
                    facecolors=colour if filled else "none",
                    edgecolors=colour,
                    lw=0.5,
                    zorder=5 if extra else 4,
                )
        n_extra = sub["only_chaining_keeps"].sum()
        ax.set_title(title)
        ax.text(
            0.97,
            0.97,
            f"{sub.height} chains\n{n_extra} keep a shuffle pair\nonly chaining keeps",
            transform=ax.transAxes,
            ha="right",
            va="top",
        )
        ax.set_yscale("log")
        ax.set_xlim(0, 14)
        ax.set_ylim(1e-3, 1e3)
        ax.set_yticks(
            [1e-3, 1e-2, 0.1, 1, 10, 100, 1e3],
            ["0.001", "0.01", "0.1", "1", "10", "100", "1000"],
        )
        ax.set_xlabel("Summed score of the chain's regions (nats)")
    axs[0].set_ylabel("E-value written for the chain")
    handles = [
        plt.Line2D(
            [],
            [],
            color=TRUE_LINE,
            lw=1,
            label="E-value from the true chance (2 regions, each above 0)",
        ),
        plt.Line2D(
            [],
            [],
            color=FORMULA_LINE,
            lw=1,
            ls="--",
            label="E-value from kmerseek's formula (2 regions)",
        ),
        plt.Line2D(
            [],
            [],
            ls="",
            marker="o",
            color=EXTRA,
            ms=3,
            label="chain that keeps a shuffle pair only chaining keeps at E <= 10",
        ),
        plt.Line2D(
            [], [], ls="", marker="o", color=pf.GREY, ms=3, label="any other chain"
        ),
        plt.Line2D(
            [],
            [],
            ls="",
            marker="o",
            mfc="none",
            mec="black",
            ms=3,
            label="open: chain of 3 or more regions",
        ),
        plt.Rectangle(
            (0, 0),
            1,
            1,
            color="#dddddd",
            label="summed score below 1: the formula gives a weaker chain a lower E-value",
        ),
        plt.Rectangle(
            (0, 0),
            1,
            1,
            color="#f2f2f2",
            label="1 to 2: the same, for chains of 3 regions only",
        ),
        plt.Line2D([], [], color="black", lw=0.5, ls=":", label="E = 10"),
    ]
    fig.legend(
        handles=handles,
        loc="upper center",
        ncol=3,
        frameon=False,
        bbox_to_anchor=(0.5, 1.16),
    )
    for ax, letter in zip(axs, "abc"):
        pf.panel_label(ax, letter)
    pf.save(fig, out)


if __name__ == "__main__":
    main(*sys.argv[1:])
