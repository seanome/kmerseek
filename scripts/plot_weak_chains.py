#!/usr/bin/env python3
"""The E-value of a chain against its summed score: what kmerseek gives after 0.6.1, the chance
in random draws, and the large-t formula used up to 0.6.1 (panels a and b), and how much that
changed each chain that both versions make at gap 100, shift 50 (panel c).

The summed score adds each region's lambda S - ln(K m n_t): its score in nats (natural-log
units) less the size of the search. The chains come from the table of
PR 185's check, docs/chain-evalue/check_56889584_chains.tsv, whose E-values are the chance
times the number of targets, 525. Later tables use the database's residues over the target's
length instead, and the script stops on them. Panel c's horizontal axis is broken at a summed
score of 14; the chains beyond it have their summed score written beside them. Chains that
only the new version makes are not drawn, since they have no old E-value. The script stops if
a chain lies outside panel c, or if a chain's E-value is not the one chain_chance.py gives. A
chain whose summed score could not be rebuilt is not in the table; check_weak_chains.py then
exits non-zero.

    python scripts/plot_weak_chains.py docs/chain-evalue/check_56889584_chains.tsv \\
        docs/images/chain_evalue_exact_25_bcl2
"""

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import polars as pl

import pubfig as pf
from chain_chance import exact_p, large_t_p
from check_weak_chains import chain_sums

N_TARGETS = 525
CAP = 10
CURVE_MAX, BREAK, RATIO_MAX_T = 8, 14, 95
BEYOND_FROM, BEYOND_WIDTH = (
    15.5,
    7,
)  # where panel c's second piece sits, in nats of the first
RATIO_RANGE = (0.7, 10)
REFERENCE_LW = (
    0.5  # cutoff and no-change lines and marker edges, thinner than the data lines
)
NEW = pf.OKABE_ITO["blue"]
OLD = pf.OKABE_ITO["vermillion"]
CROSSES = pf.OKABE_ITO["orange"]
HEADER = (
    "a, b: calculated for a database of 525 proteins. c: every chain that both versions of "
    "kmerseek make at gap 100, shift 50, with 3 alphabets:\n"
    "hp_lehninger2, k=15 (AFGILMPVWY hydrophobic, CDEHKNQRST polar); gbmr4, k=10 (YFLIVMCWH, "
    "ADKERNTSQ, G, P); protein20, k=5 (all 20 amino acids apart).\n"
    "Queries: the 25 BCL-2-like test proteins. Database: those 25 and 20 dipeptide shuffles of "
    "each. A lower E-value means a chain less likely by chance.\n"
    "The vertical axes are spaced by ratio: 1 to 10 takes as much room as 10 to 100."
)


def draw_curves(ax, r):
    """E-value of a chain of r regions against its summed score."""
    t = np.linspace(0.01, CURVE_MAX, 400)
    sums = chain_sums(r)
    at = np.arange(0, CURVE_MAX + 0.1, 0.5)
    drawn = (1 - np.searchsorted(sums, at) / len(sums)) * N_TARGETS
    ax.axhline(CAP, color="black", lw=REFERENCE_LW, ls=":", zorder=1)
    ax.plot(t, [large_t_p(x, r) * N_TARGETS for x in t], color=OLD, ls="--", zorder=2)
    ax.plot(t, [exact_p(x, r) * N_TARGETS for x in t], color=NEW, zorder=3)
    ax.scatter(
        at,
        drawn,
        s=9,
        facecolors="white",
        edgecolors="black",
        lw=REFERENCE_LW,
        zorder=4,
        clip_on=False,
    )
    ax.set_yscale("log")
    ax.set_xlim(-0.2, CURVE_MAX)
    ax.set_ylim(0.3, 300)
    ax.set_yticks([1, 10, 100], ["1", "10", "100"])
    ax.set_ylabel(f"E-value, chain of {r} regions")
    ax.set_xlabel("Summed score (nats)")


def panel_c_x(t):
    """Where a summed score goes on panel c's broken axis: as it is up to BREAK, then BREAK to
    RATIO_MAX_T squeezed into BEYOND_WIDTH."""
    beyond = (t - BREAK) / (RATIO_MAX_T - BREAK) * BEYOND_WIDTH + BEYOND_FROM
    return np.where(t <= BREAK, t, beyond)


def label_strong_chains(ax, df):
    """Writes the summed score beside each chain beyond the break, and marks the break."""
    beyond = df.filter(pl.col("t") > BREAK).with_columns(pl.col("t").round(1))
    for t, n in beyond.group_by("t").len().sort("t").rows():
        ax.annotate(
            f"{t}" + (f" ({n})" if n > 1 else ""),
            (float(panel_c_x(t)), 1),  # above the no-change line
            xytext=(0, 5),
            textcoords="offset points",
            rotation=90,
            ha="center",
            va="bottom",
            fontsize=plt.rcParams["legend.fontsize"],
        )
    to_axes = ax.get_xaxis_transform()
    ax.plot(
        [BREAK, BEYOND_FROM],
        [0, 0],
        color="white",
        lw=2,
        transform=to_axes,
        clip_on=False,
    )
    for x in (BREAK, BEYOND_FROM):
        ax.plot(
            [x - 0.25, x + 0.25],
            [-0.02, 0.02],
            color="black",
            lw=plt.rcParams["axes.linewidth"],
            transform=to_axes,
            clip_on=False,
        )


def draw_ratios(ax, df):
    """New E-value over old for every chain, against its summed score."""
    ax.axhline(1, color="black", lw=REFERENCE_LW, zorder=1)
    crosses = (pl.col("e_old") <= CAP) != (pl.col("region_evalue") <= CAP)
    # Triangles go on top, so that the diamond does not hide one beside it.
    for members, marker, filled, order in (
        (pl.col("region_n_chained") == 2, "o", True, 3),
        (pl.col("region_n_chained") > 2, "^", False, 5),
    ):
        for highlight in (False, True):
            group = df.filter(members & (crosses == highlight))
            colour = CROSSES if highlight else pf.GREY
            ax.scatter(
                panel_c_x(group["t"].to_numpy()),
                group["ratio"],
                s=16 if highlight else 6,
                marker="D" if highlight else marker,
                facecolors=colour if filled else "none",
                edgecolors="black" if highlight else colour,
                lw=REFERENCE_LW,
                zorder=4 if highlight else order,
            )
    ax.text(
        0.97,
        0.97,
        f"{df.height} chains made by both.\nPast the break: summed\nscore written; (2): two chains",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=plt.rcParams["legend.fontsize"],
    )
    ax.set_yscale("log")
    ax.set_xlim(-0.35, BEYOND_FROM + BEYOND_WIDTH)
    ax.set_ylim(*RATIO_RANGE)
    ax.set_yticks([0.7, 1, 2, 5, 10], ["0.7", "1", "2", "5", "10"])
    ax.minorticks_off()
    ticks = [0, 5, 10, 50, 90]
    ax.set_xticks([float(panel_c_x(t)) for t in ticks], [str(t) for t in ticks])
    label_strong_chains(ax, df)
    ax.set_ylabel("New E-value / old E-value")
    ax.set_xlabel("Summed score (nats)")


def legend_handles():
    line = lambda **style: plt.Line2D([], [], **style)
    dot = lambda **style: plt.Line2D(
        [], [], ls="", marker=style.pop("marker", "o"), ms=3, **style
    )
    return [
        line(color=NEW, label="a, b: new, the exact chance"),
        dot(
            mfc="white",
            mec="black",
            label="a, b: 4 million random draws from the model",
        ),
        line(color=OLD, ls="--", label="a, b: old formula (0.6.1 and earlier)"),
        line(
            color="black",
            lw=REFERENCE_LW,
            ls=":",
            label="a, b: E = 10, the default cutoff",
        ),
        dot(color=pf.GREY, label="c: chain of 2 regions"),
        dot(marker="^", mfc="none", mec=pf.GREY, label="c: chain of 3 or more regions"),
        dot(marker="D", mfc=CROSSES, mec="black", label="c: chain that crosses E = 10"),
        line(color="black", lw=REFERENCE_LW, label="c: no change"),
    ]


def main(chains_tsv, out):
    df = pl.read_csv(chains_tsv, separator="\t").filter(pl.col("mode") == "chain100")
    for t, r, e in df.select("t", "region_n_chained", "region_evalue").iter_rows():
        assert abs(exact_p(t, r) * N_TARGETS / e - 1) < 1e-6, (t, r, e)
    df = df.filter(pl.col("e_old").is_not_null())
    df = df.with_columns((pl.col("region_evalue") / pl.col("e_old")).alias("ratio"))
    assert df["ratio"].is_between(*RATIO_RANGE).all(), "a chain outside panel c"
    assert df["t"].max() <= RATIO_MAX_T, "a chain outside panel c"
    pf.use_style()
    fig, axs = pf.figure(pf.TWO_COLUMN_MM, 78, ncols=3)
    draw_curves(axs[0], 2)
    draw_curves(axs[1], 3)
    draw_ratios(axs[2], df)
    # The header is the legend's title, so the layout stacks the two instead of overlapping
    # them.
    fig.legend(
        handles=legend_handles(),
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
