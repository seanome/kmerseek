#!/usr/bin/env python3
"""The case of `test_chain_has_to_beat_its_best_members_corrected_evalue` (src/rust/search.rs):
two regions, their E-values before and after the factor for whole raw scores, and the E-value
of the chain that would join them. The chain is made only when it is no higher than the lowest
E-value its members are written with.

    python scripts/plot_chain_vs_corrected_member.py \\
        docs/images/chain_vs_corrected_member_evalue_made_up_hp_pattern
"""

import math
import sys

import matplotlib

matplotlib.use("Agg")
import pubfig as pf

# The numbers of the Rust test.
PATTERN = "hpphhpphphphhppphhhppphhp"
MEMBERS = ((0, 12), (14, 22))
LAMBDA, K, QUERY_LENGTH, MEAN_TARGET_LENGTH, N_TARGETS = 2.0, 0.1, 25, 25, 100
# Both members' region_ka_evalue over the chain's, and whether the factor applies.
CASES = ((2, False), (2, True), (4, True))

MEMBER, CHAIN = pf.OKABE_ITO["blue"], pf.OKABE_ITO["vermillion"]


def factor():
    return (1 - math.exp(-LAMBDA)) / LAMBDA


def chain_evalue():
    """Karlin & Altschul 1993: e^-t t^(r-1) / (r! (r-1)!) with r = 2, times the targets."""
    ln_kmn = math.log(K * QUERY_LENGTH * MEAN_TARGET_LENGTH)
    t = sum(LAMBDA * (end - start) - ln_kmn for start, end in MEMBERS)
    return N_TARGETS * math.exp(-t) * t / 2


def draw_regions(ax):
    for row, name in ((1, "query"), (0, "target")):
        ax.text(-1, row, name, ha="right", va="center")
        for i, letter in enumerate(PATTERN):
            ax.text(i + 0.5, row, letter, ha="center", va="center", family="monospace")
    for i, (start, end) in enumerate(MEMBERS, 1):
        ax.plot([start, end], [1.75, 1.75], color=MEMBER, lw=3, solid_capstyle="butt")
        ax.text((start + end) / 2, 2.1, f"region {i}: {end - start} aa", ha="center", va="bottom")
    ax.set(xlim=(-4, len(PATTERN)), ylim=(-0.5, 3))
    ax.axis("off")


def draw_evalues(ax):
    ax.axvline(1, color=CHAIN, label="the chain of both regions")
    for y, (ratio, corrected) in enumerate(CASES):
        written = ratio * factor() if corrected else ratio
        if corrected:
            ax.annotate("", (written, y), (ratio, y),
                        arrowprops=dict(arrowstyle="->", color=pf.GREY, lw=0.5, shrinkA=3, shrinkB=3))
            ax.plot(ratio, y, "o", mfc="white", mec=MEMBER, label="each region, before the factor")
        ax.plot(written, y, "o", color=MEMBER, label="each region, as written")
        ax.text(written, y - 0.2, f"{written:.3g}", ha="center", va="bottom")
        made = written >= 1
        ax.text(4.9, y, "chain made:\none row" if made else "chain not made:\ntwo rows", va="center")
    ax.set(xlim=(0, 4.7), ylim=(len(CASES) - 0.5, -0.6), yticks=range(len(CASES)))
    ax.set_yticklabels(
        f"regions at {r}, " + (f"factor {factor():.3f}" if c else "no factor") for r, c in CASES
    )
    ax.set_xlabel(f"E-value, in multiples of the chain's ({chain_evalue():.1e}); lower is stronger")


def main():
    pf.use_style()
    fig, (top, bottom) = pf.figure(
        pf.TWO_COLUMN_MM, 80, nrows=2, gridspec_kw=dict(height_ratios=[1, 2])
    )
    draw_regions(top)
    draw_evalues(bottom)
    fig.suptitle(
        "A chain has to beat the E-value its strongest region is written with\n"
        f"Made-up pair: the same {len(PATTERN)} h/p letters (hydrophobic, polar) in both proteins; "
        f"lambda {LAMBDA:g}, K {K}, {N_TARGETS} targets. The regions' E-values are set by hand.",
        fontsize=7,
    )
    handles = dict(zip(*reversed(bottom.get_legend_handles_labels())))
    bottom.legend(handles.values(), handles, loc="lower center", bbox_to_anchor=(0.5, 1), ncol=3)
    pf.save(fig, sys.argv[1], formats=("svg", "png"))
    print(f"factor {factor():.6f}, chain E-value {chain_evalue():.4e}")


if __name__ == "__main__":
    main()
