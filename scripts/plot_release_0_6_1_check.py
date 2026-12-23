#!/usr/bin/env python3
"""Each pair whose lowest region E-value or number of rows differs between 0.6.0 and 0.6.1,
from scripts/release_0_6_1_check.sbatch (job 56734010). Every other pair, and every pair in
the searches without chaining, is the same in both builds. A pair whose E-value is the same
in both sits on the diagonal; the panel titles count only pairs whose E-value changed.

    python scripts/plot_release_0_6_1_check.py \\
        docs/release-0.6.1/check_56734010_pairs.tsv docs/images/release_0_6_1_check_25_bcl2
"""

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import polars as pl

import pubfig as pf

KIND = {"real": pf.OKABE_ITO["blue"], "shuffle": pf.GREY}
MODE = {"chain30": ("o", "gap 30, shift 10 (pipelines)"), "chain100": ("s", "gap 100, shift 50")}
ALPHABET = {"hp_lehninger2": "hp_lehninger2 k15", "gbmr4": "gbmr4 k10", "protein20": "protein20 k5"}
HEADER = (
    "kmerseek 0.6.0 against 0.6.1. Queries: the 25 BCL-2-like test proteins. Database: those 25 "
    "and 20 dipeptide shuffles of each (525 proteins).\n"
    "hp_lehninger2: AFGILMPVWY hydrophobic, CDEHKNQRST polar. gbmr4: YFLIVMCWH, ADKERNTSQ, G, "
    "P. Both axes are spaced by ratio: 0.01 to 0.1 takes as much room as 10 to 100."
)
MARKER_LW = 0.8  # outline of the open squares, so they show at 18 points
REFERENCE_LW = 0.5  # the diagonal, thinner than the data marks
CAP_LW = 0.3  # the E = 10 and E = 0.001 lines, thinnest


def main(pairs_tsv, out):
    df = pl.read_csv(pairs_tsv, separator="\t").filter(pl.col("mode") != "nochain")
    pf.use_style()
    fig, axs = pf.figure(pf.TWO_COLUMN_MM, 80, ncols=3, sharex=True, sharey=True)
    for ax, (alphabet, title) in zip(axs, ALPHABET.items()):
        sub = df.filter(pl.col("alphabet") == alphabet)
        for (mode, kind), grp in sub.group_by(["mode", "kind"], maintain_order=True):
            marker, _ = MODE[mode]
            # Gap 30 drawn smaller and on top: its pairs also change at gap 100, often to
            # the same values, and would otherwise hide under the open squares.
            ax.scatter(
                grp["e_old"],
                grp["e_new"],
                marker=marker,
                s=6 if mode == "chain30" else 18,
                facecolor="none" if mode == "chain100" else KIND[kind],
                edgecolor=KIND[kind],
                lw=MARKER_LW,
                zorder=4 if mode == "chain30" else 3,
            )
        ax.plot([1e-3, 200], [1e-3, 200], color="black", lw=REFERENCE_LW, zorder=1)
        for cap in (10, 1e-3):
            ax.axhline(cap, color="black", lw=CAP_LW, ls=":")
            ax.axvline(cap, color="black", lw=CAP_LW, ls=":")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ticks = [1e-3, 1e-2, 0.1, 1, 10, 100]
        labels = ["0.001", "0.01", "0.1", "1", "10", "100"]
        ax.set_xticks(ticks, labels)
        ax.set_yticks(ticks, labels)
        ax.minorticks_off()
        ax.set_xlim(5e-4, 200)
        ax.set_ylim(5e-4, 200)
        moved = sub.filter(pl.col("e_old") != pl.col("e_new"))
        n = {m: moved.filter(pl.col("mode") == m).height for m in MODE}
        ax.set_title(
            f"{title}\nE-value changed: {n['chain30']} at 30/10, {n['chain100']} at 100/50"
        )
        ax.set_xlabel("Lowest E-value, 0.6.0")
    axs[0].set_ylabel("Lowest E-value, 0.6.1")
    handles = [
        plt.Line2D([], [], ls="", marker="o", color=KIND["real"], label="pair of real proteins"),
        plt.Line2D(
            [], [], ls="", marker="o", color=KIND["shuffle"], label="pair with a shuffled protein"
        ),
        plt.Line2D([], [], ls="", marker="o", color="black", label=MODE["chain30"][1]),
        plt.Line2D([], [], ls="", marker="s", mfc="none", color="black", label=MODE["chain100"][1]),
        plt.Line2D([], [], color="black", lw=REFERENCE_LW, label="same in both builds"),
        plt.Line2D([], [], color="black", lw=CAP_LW, ls=":", label="E = 10 and E = 0.001"),
    ]
    # The header is the legend's title, so the layout stacks the two instead of overlapping
    # them.
    fig.legend(
        handles=handles,
        loc="outside upper center",
        ncol=3,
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
