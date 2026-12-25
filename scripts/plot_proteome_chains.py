#!/usr/bin/env python3
"""Draws the chance pairs in the E. coli and yeast searches by target length, at E <= 10, gap 100
and shift 50, for the three alphabets together: pairs found over the number expected (panel a),
and the share of the pairs added by chaining that falls on each target length (panel b).

Reads <prefix>table1_total_pairs.tsv and <prefix>table2_added_pairs.tsv, which
scripts/summarise_proteome_chains.py writes, and writes <out>.pdf, .svg and .png.

    python scripts/plot_proteome_chains.py docs/chain-evalue/proteomes_56941518_ \\
        docs/images/chance_pairs_by_target_length_ecoli_yeast
"""

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import polars as pl

import pubfig as pf

LENGTHS = ["1-200", "201-400", "401-800", "801+"]
OLD = dict(color=pf.OKABE_ITO["vermillion"], marker="s", label="Chained, before")
NEW = dict(color=pf.OKABE_ITO["blue"], marker="o", label="Chained, now")
PLAIN = dict(color=pf.GREY, marker="^", label="Unchained")
EXPECTED = dict(
    color="#d9d9d9",
    lw=5,
    solid_capstyle="butt",
    zorder=0,
    label="Expected by chance",
)


def read(path):
    table = pl.read_csv(path, separator="\t").filter(
        pl.col("alphabet") == "all",
        pl.col("cutoff") == 10,
        pl.col("mode") == "chain100",
    )
    assert table["target_length"].to_list() == LENGTHS
    return table


def main(prefix, out):
    total = read(f"{prefix}table1_total_pairs.tsv")
    added = read(f"{prefix}table2_added_pairs.tsv")
    pf.use_style()
    fig, (a, b) = pf.figure(pf.TWO_COLUMN_MM, 70, ncols=2)
    a.plot(LENGTHS, [1] * len(LENGTHS), **EXPECTED)
    a.plot(LENGTHS, total["pairs_nochain"] / total["expected"], **PLAIN)
    a.plot(LENGTHS, total["old_over_expected"], **OLD)
    a.plot(LENGTHS, total["new_over_expected"], **NEW)
    a.set_ylim(0, 1.05)
    a.set_ylabel("Chance pairs found / expected")
    b.plot(LENGTHS, 100 * added["expected_share"], **EXPECTED)
    b.plot(LENGTHS, 100 * added["added_old_share"], **OLD)
    b.plot(LENGTHS, 100 * added["added_new_share"], **NEW)
    b.set_ylim(0, 50)
    b.set_ylabel("Share of pairs added by chaining (%)")
    for ax, letter in ((a, "a"), (b, "b")):
        ax.set_xlabel("Target length (aa)")
        pf.panel_label(ax, letter)
    pf.shared_legend(fig)
    pf.save(fig, out)


if __name__ == "__main__":
    main(*sys.argv[1:])
