#!/usr/bin/env python3
"""Chance hits among a release check's shuffles, against what the E-values predict, and the
lengths of the regions behind them, from the two tables scripts/count_shuffle_chance_hits.py
writes. Left: counted shuffle pairs divided by the expected count at three E-value cutoffs;
1 means the E-values give as many chance hits as they say. The grey band is where 95% of
counts fall when the E-values are right (Poisson around the expected count). Right: the
length of each region with E <= 10 on a shuffle, with each alphabet's k.

    python scripts/plot_shuffle_chance_hits.py docs/release-0.6.1/check_56844794_chance_hits \\
        docs/images/release_0_6_1_shuffle_chance_hits_25_bcl2
"""

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import polars as pl
from scipy.stats import poisson

import pubfig as pf

ALPHABET = {
    "hp_lehninger2": pf.OKABE_ITO["blue"],
    "gbmr4": pf.OKABE_ITO["orange"],
    "protein20": pf.OKABE_ITO["vermillion"],
}
TITLES = (
    "Query-shuffle pairs at or below the cutoff, own shuffles left out",
    "Regions behind those pairs",
)
HEADER = ("kmerseek 0.6.1, no chaining. Queries: the 25 BCL-2-like test proteins. Database: those 25 "
          "and 20 dipeptide shuffles of each (525 proteins).")


def calibration(ax, counts):
    cutoffs = sorted(counts["max_evalue"].unique())
    expected = counts.group_by("max_evalue").agg(pl.col("expected").first()).sort("max_evalue")["expected"]
    low = [poisson.ppf(0.025, e) / e for e in expected]
    high = [poisson.ppf(0.975, e) / e for e in expected]
    ax.fill_between(cutoffs, low, high, color="#e6e6e6", lw=0, zorder=0)
    ax.axhline(1, color="black", lw=0.5, zorder=1)
    for alphabet, colour in ALPHABET.items():
        sub = counts.filter(pl.col("alphabet") == alphabet).sort("max_evalue")
        ratio = sub["pairs_counted"] / sub["expected"]
        k = sub["k"][0]
        ax.plot(sub["max_evalue"], ratio, color=colour, marker="o", ms=3, zorder=3,
                label=f"{alphabet} k{k}: {sub['pairs_scored'][0]:,} of 12,000 pairs share 2 k-mers")
    ax.set_xscale("log")
    ax.set_xticks(cutoffs, [f"{c:g}" for c in cutoffs])
    ax.minorticks_off()
    ax.set_xlabel("E-value cutoff")
    ax.set_ylabel("Shuffle pairs counted / expected")
    ax.set_ylim(0, 2.8)


def region_lengths(ax, lengths):
    ax.axvline(20, color="black", lw=0.5, ls=":", zorder=1)
    for y, (alphabet, colour) in enumerate(ALPHABET.items()):
        row = lengths.filter(pl.col("alphabet") == alphabet).row(0, named=True)
        ax.hlines(y, row["min"], row["max"], color=colour, lw=1, zorder=2)
        ax.hlines(y, row["q25"], row["q75"], color=colour, lw=5, zorder=3)
        ax.plot(row["median"], y, "o", color="white", mec=colour, ms=3, zorder=4)
        ax.plot(row["k"], y, "|", color="black", ms=8, mew=1, zorder=5)
        ax.text(row["max"] + 3, y, f"{row['regions']} regions, {row['at_most_20_residues']} of 20 residues or fewer",
                va="center", fontsize=plt.rcParams["legend.fontsize"])
    ax.set_yticks(range(len(ALPHABET)), list(ALPHABET))
    ax.set_ylim(len(ALPHABET) - 0.5, -0.5)
    ax.set_xlim(0, 150)
    ax.set_xlabel("Length of a region with E <= 10 on a shuffle (residues)")


def main(prefix, out):
    counts = pl.read_csv(f"{prefix}.tsv", separator="\t")
    lengths = pl.read_csv(f"{prefix}_region_lengths.tsv", separator="\t")
    if counts.height != 9 or lengths.height != 3:
        sys.exit("expected 3 alphabets x 3 cutoffs and 3 length rows")
    pf.use_style()
    fig, axs = pf.figure(pf.TWO_COLUMN_MM, 78, ncols=2)
    calibration(axs[0], counts)
    region_lengths(axs[1], lengths)
    handles, labels = axs[0].get_legend_handles_labels()
    handles += [plt.Rectangle((0, 0), 1, 1, color="#e6e6e6"),
                plt.Line2D([], [], color="grey", lw=1), plt.Line2D([], [], color="grey", lw=5),
                plt.Line2D([], [], color="black", marker="|", ls="none", ms=8)]
    labels += ["95% of counts if the E-values are right", "shortest to longest region",
               "middle half of regions (white dot: median)", "k, the shortest possible region"]
    fig.legend(handles, labels, loc="outside upper center", ncol=2, frameon=False, title=HEADER)
    for ax, letter, title in zip(axs, "ab", TITLES):
        pf.panel_label(ax, letter)
        ax.set_title(title, loc="left")
    pf.save(fig, out)


if __name__ == "__main__":
    main(*sys.argv[1:])
