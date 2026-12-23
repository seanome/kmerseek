#!/usr/bin/env python3
"""Every chain of a release 0.6.1 check at gap 100, shift 50: its summed score against the
E-value written for it, from the table scripts/check_weak_chains.py writes. The summed score
adds each region's lambda S - ln(K m n_t): its score in nats (natural-log units) less the size
of the search. The two lines are the E-value of a two-member chain from the formula kmerseek
uses and from the true chance (random draws in which both regions score above 0, as
`chain_regions` requires), over the 525 targets. Left of a summed score of 1 the formula's
E-value falls as the chain gets weaker.

The axes stop at a summed score of 14 and an E-value of 0.001. Chains beyond them are counted
in each panel's text, not drawn; the script stops if a chain lies beyond the axes in any other
direction, or if the table has a chain whose summed score could not be rebuilt.

    python scripts/plot_weak_chains.py docs/release-0.6.1/check_<job>_chains.tsv \\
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
X_MAX, Y_MIN, Y_MAX = 14, 1e-3, 1e3
REFERENCE_LW = 0.5  # the E = 10 line and marker edges, thinner than the data lines
EXTRA = pf.OKABE_ITO["vermillion"]
TRUE_LINE = "black"
FORMULA_LINE = pf.OKABE_ITO["reddish_purple"]


HEADER = (
    "kmerseek 0.6.1, chaining at gap 100, shift 50. Queries: the 25 BCL-2-like test proteins. "
    "Database: those 25 and 20 dipeptide shuffles of each (525 proteins).\n"
    "hp_lehninger2: AFGILMPVWY hydrophobic, CDEHKNQRST polar. gbmr4: YFLIVMCWH, ADKERNTSQ, G, "
    "P. The E-value axis is spaced by ratio: 0.01 to 0.1 takes as much room as 10 to 100."
)


def curves():
    """E-value of a two-member chain against its summed score: formula and true chance."""
    t = np.linspace(0.01, X_MAX, 400)
    formula = np.exp(-t) * t / 2 * N_TARGETS
    sums = chain_sums(2)
    true = (1 - np.searchsorted(sums, t) / len(sums)) * N_TARGETS
    return t, formula, true


def main(chains_tsv, out):
    df = pl.read_csv(chains_tsv, separator="\t").filter(pl.col("mode") == "chain100")
    assert df["t"].null_count() == 0, "a chain without a summed score"
    beyond = (pl.col("t") > X_MAX) | (pl.col("region_evalue") < Y_MIN)
    corner = (pl.col("t") > X_MAX) & (pl.col("region_evalue") < Y_MIN)
    assert df.filter(beyond & ~corner).height == 0, "a chain beyond only one axis limit"
    assert df.filter(pl.col("region_evalue") > Y_MAX).height == 0
    t, formula, true = curves()
    pf.use_style()
    fig, axs = pf.figure(pf.TWO_COLUMN_MM, 80, ncols=3, sharex=True, sharey=True)
    for ax, (alphabet, title) in zip(axs, ALPHABET.items()):
        sub = df.filter(pl.col("alphabet") == alphabet)
        ax.axvspan(0, 1, color="#dddddd", lw=0, zorder=0)
        ax.axvspan(1, 2, color="#f2f2f2", lw=0, zorder=0)
        ax.axhline(10, color="black", lw=REFERENCE_LW, ls=":", zorder=1)
        ax.plot(t, true, color=TRUE_LINE, zorder=2)
        ax.plot(t, formula, color=FORMULA_LINE, ls="--", zorder=3)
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
                    lw=REFERENCE_LW,
                    zorder=5 if extra else 4,
                )
        n_extra = sub["only_chaining_keeps"].sum()
        n_beyond = sub.filter(beyond).height
        ax.set_title(title)
        # Lower left, under the curves. A chain of many weak regions could land there, so
        # check that none of this check's chains does.
        under_text = (pl.col("t") < 12) & (pl.col("region_evalue") < 0.015)
        assert (
            sub.filter(under_text).height == 0
        ), "a chain would sit under the panel text"
        ax.text(
            0.03,
            0.03,
            f"{sub.height} chains, {n_beyond} beyond the axes\n"
            f"(summed score above {X_MAX}, E below {Y_MIN:g})\n"
            f"{n_extra} keep a shuffle pair only chaining keeps",
            transform=ax.transAxes,
            ha="left",
            va="bottom",
            fontsize=plt.rcParams["legend.fontsize"],
        )
        ax.set_yscale("log")
        ax.set_xlim(0, X_MAX)
        ax.set_ylim(Y_MIN, Y_MAX)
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
            label="E-value from the true chance (2 regions, each above 0)",
        ),
        plt.Line2D(
            [],
            [],
            color=FORMULA_LINE,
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
        plt.Line2D([], [], color="black", lw=REFERENCE_LW, ls=":", label="E = 10"),
    ]
    # The header is the legend's title, so the layout stacks the two instead of overlapping
    # them.
    fig.legend(
        handles=handles,
        loc="outside upper center",
        ncol=2,
        frameon=False,
        title=HEADER,
        title_fontsize=plt.rcParams["legend.fontsize"],
        alignment="left",
    )
    for ax, letter in zip(axs, "abc"):
        pf.panel_label(ax, letter)
    pf.save(fig, out)


if __name__ == "__main__":
    main(*sys.argv[1:])
