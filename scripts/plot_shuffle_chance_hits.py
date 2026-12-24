#!/usr/bin/env python3
"""Chance hits among a release check's shuffles, against what the E-values predict, and the
lengths of the regions behind them, from the two tables scripts/count_shuffle_chance_hits.py
writes. Left: counted shuffle pairs divided by the expected count at three E-value cutoffs;
1 means the E-values give as many chance hits as they say, above 1 more. The grey band is
where 95% of counts fall when the E-values are right (Poisson around the expected count).
Right: the length of each region with E <= 10 on a shuffle, with each alphabet's k.

    python scripts/plot_shuffle_chance_hits.py docs/release-0.6.1/check_56844794_chance_hits \\
        docs/images/release_0_6_1_shuffle_chance_hits_25_bcl2
"""

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import polars as pl
from scipy.stats import poisson

import pubfig as pf

TITLES = (
    "Query-shuffle pairs at or below the cutoff, own shuffles left out",
    "Regions behind those pairs",
)
HEADER = (
    "kmerseek 0.6.1, extended regions, Karlin-Altschul E-values, no chaining. Queries: the 25 "
    "BCL-2-like test proteins. Database: those 25 and 20 dipeptide shuffles of each (525 proteins).\n"
    "hp_lehninger2: AFGILMPVWY hydrophobic, CDEHKNQRST polar. gbmr4: YFLIVMCWH, ADKERNTSQ, G, P. "
    "Both x axes are spaced by ratio: 0.1 to 1 takes as much room as 1 to 10, and 5 to 10 residues as 50 to 100."
)
BAND = "#e6e6e6"  # where 95% of counts fall if the E-values are right
DATA_MS = 3  # points in panel a, median dot in panel b
RANGE_LW = 1  # shortest to longest region
BOX_LW = 5  # middle half of the regions
K_MS = 4  # the triangle under each row at k
REFERENCE_LW = 0.5  # the line at 1 and the line at 20 residues
SHORT = 20  # residues: the region length the right panel marks


def calibration(ax, counts):
    cutoffs = sorted(counts["max_evalue"].unique())
    expected = counts.group_by("max_evalue").agg(pl.col("expected").first()).sort("max_evalue")["expected"]
    low = [poisson.ppf(0.025, e) / e for e in expected]
    high = [poisson.ppf(0.975, e) / e for e in expected]
    ax.fill_between(cutoffs, low, high, color=BAND, lw=0, zorder=0)
    ax.axhline(1, color="black", lw=REFERENCE_LW, zorder=1)
    for alphabet, colour in pf.ALPHABET_COLOURS.items():
        sub = counts.filter(pl.col("alphabet") == alphabet).sort("max_evalue")
        ratio = sub["pairs_counted"] / sub["expected"]
        ax.plot(sub["max_evalue"], ratio, color=colour, marker="o", ms=DATA_MS, zorder=3,
                label=f"{alphabet} k{sub['k'][0]}: {sub['pairs_scored'][0]:,} of "
                      f"{sub['pairs_possible'][0]:,} pairs share at least 2 k-mers")
    ax.set_xscale("log")
    ax.set_xticks(cutoffs, [f"{c:g}" for c in cutoffs])
    ax.minorticks_off()
    ax.set_xlabel("E-value cutoff")
    ax.set_ylabel("Shuffle pairs counted / expected")
    ax.set_ylim(0, 2.8)


def region_lengths(ax, lengths):
    ax.axvline(SHORT, color=pf.GREY, lw=REFERENCE_LW, ls="--", zorder=1)
    for y, (alphabet, colour) in enumerate(pf.ALPHABET_COLOURS.items()):
        row = lengths.filter(pl.col("alphabet") == alphabet).row(0, named=True)
        ax.hlines(y, row["min"], row["max"], color=colour, lw=RANGE_LW, zorder=2)
        ax.hlines(y, row["q25"], row["q75"], color=colour, lw=BOX_LW, zorder=3)
        if row["q25"] == row["q75"]:  # the middle half is one length: a square, so it still shows
            ax.plot(row["q25"], y, "s", color=colour, ms=BOX_LW, mew=0, zorder=3)
        ax.plot(row["median"], y, "|", color="white", ms=BOX_LW, mew=1, zorder=4)
        ax.plot(row["k"], y + 0.22, "^", color="black", ms=K_MS, zorder=5)
        ax.text(max(row["max"], SHORT) * 1.15, y,
                f"{row['regions']} regions; {row['at_most_20_residues']} at {SHORT} residues or fewer",
                va="center", fontsize=plt.rcParams["legend.fontsize"])
    ax.set_xscale("log")
    ticks = [5, 10, 20, 50, 100]
    ax.set_xticks(ticks, [str(t) for t in ticks])
    ax.minorticks_off()
    ax.set_yticks(range(len(pf.ALPHABET_COLOURS)), list(pf.ALPHABET_COLOURS))
    ax.set_ylim(len(pf.ALPHABET_COLOURS) - 0.5, -0.5)
    ax.set_xlim(4, 400)
    ax.set_xlabel("Length of a region with E <= 10 on a shuffle (residues)")


def main(prefix, out):
    counts = pl.read_csv(f"{prefix}.tsv", separator="\t")
    lengths = pl.read_csv(f"{prefix}_region_lengths.tsv", separator="\t")
    if counts.height != 9 or lengths.height != 3:
        sys.exit("expected 3 alphabets x 3 cutoffs and 3 length rows")
    pf.use_style()
    fig, axs = pf.figure(pf.TWO_COLUMN_MM, 82, ncols=2)
    calibration(axs[0], counts)
    region_lengths(axs[1], lengths)
    handles, labels = axs[0].get_legend_handles_labels()
    handles += [plt.Rectangle((0, 0), 1, 1, color=BAND),
                plt.Line2D([], [], color="black", lw=REFERENCE_LW),
                plt.Line2D([], [], color=pf.GREY, lw=RANGE_LW), plt.Line2D([], [], color=pf.GREY, lw=BOX_LW),
                plt.Line2D([], [], color="black", marker="^", ls="none", ms=K_MS),
                plt.Line2D([], [], color=pf.GREY, lw=REFERENCE_LW, ls="--")]
    labels += ["a: 95% of counts if the E-values are right",
               "a: 1, as many chance hits as the E-values predict (above: more)",
               "b: shortest to longest region", "b: middle half of regions (white tick: median)",
               "b: k, the shortest possible region", f"b: {SHORT} residues"]
    fig.legend(handles, labels, loc="outside upper center", ncol=2, frameon=False, title=HEADER)
    for ax, letter, title in zip(axs, "ab", TITLES):
        pf.panel_label(ax, letter)
        ax.set_title(title, loc="left")
    pf.save(fig, out)


if __name__ == "__main__":
    main(*sys.argv[1:])
