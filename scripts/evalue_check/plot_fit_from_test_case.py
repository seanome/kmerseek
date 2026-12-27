"""Draw the counts behind test_fit_from_seed_reads_no_bin_below_it (src/rust/search.rs).

usage: plot_fit_from_test_case.py COUNTS.tsv OUT_WITHOUT_SUFFIX
COUNTS has columns x, real, shuffled: regions in each bin 0.5 wide.
Uses the matplotlib style in the folder named by PUBFIG (nature.mplstyle and pubfig.py).
"""

import csv
import os
import sys

sys.path.insert(0, os.environ["PUBFIG"])
import pubfig as pf  # noqa: E402

SEED_X = 9.0
LAST_X = 12.0
FITS = (("default fit, r_database 0.651", 8.5, "#D55E00", 1.9),
        ("fit from the seed, r_database 0.679", 9.0, "#0072B2", 1.4))  # fmt: skip


def main(counts, out):
    with open(counts) as handle:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(handle, delimiter="\t")]
    pf.use_style()
    fig, axs = pf.figure(pf.ONE_COLUMN_MM, 62)
    ax = axs if not hasattr(axs, "__len__") else axs[0]
    for column, marker, colour, label in (("real", "o", "#222222", "25 proteins"),
                                          ("shuffled", "x", "#999999", "same, shuffled")):  # fmt: skip
        shown = [(r["x"], r[column]) for r in rows if r[column] > 0]
        ax.plot(*zip(*shown), marker, color=colour, ms=3, label=label)
    for label, low, colour, y in FITS:
        ax.plot([low, LAST_X], [y, y], color=colour, lw=2, solid_capstyle="butt", label=label)
    ax.axvline(SEED_X - 0.25, color="#CC79A7", lw=0.8, ls="--", label="the seed: one matching k-mer")
    ax.axhline(30, color="#bbbbbb", lw=0.5, label="30 regions, the least a fitted bin needs")
    ax.set_xlim(3, 21)
    ax.set_yscale("log")
    ax.set_yticks([1, 10, 100, 1000], ["1", "10", "100", "1,000"])
    ax.set_xlabel("Region score x (polarity4, k = 9)")
    ax.set_ylabel("Regions in the bin")
    pf.shared_legend(fig, ncol=2)
    pf.save(fig, out)


if __name__ == "__main__":
    main(*sys.argv[1:])
