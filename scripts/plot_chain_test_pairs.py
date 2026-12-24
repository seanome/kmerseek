#!/usr/bin/env python3
"""The made-up protein pairs of the four Rust tests whose expected chain E-value changed when the
exact chance replaced the large-t formula: the residues of both proteins, which matched regions
are chained, and the chain's E-value in 0.6.1 and in this version.

The sequences, regions, settings and expected E-values are copied by hand from the tests in
src/rust/search.rs; if a test changes, change CASES too. The script stops if a region's
hydrophobic/polar letters differ, or if a new E-value is not the one copied.

    python scripts/plot_chain_test_pairs.py docs/images/chain_evalue_test_pairs
"""

import math
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from scipy.optimize import brentq

import pubfig as pf
from chain_chance import exact_p, large_t_p

PATTERN = "hpphhpphphphhppphhhppphhp"
CHAINED, ALONE = pf.OKABE_ITO["orange"], "#dddddd"


def residues(pattern):
    """The raw sequence `sketch_from_hp_pattern` makes from a hydrophobic/polar pattern."""
    letters, seen = {"h": "AFILMV", "p": "DEKNQR"}, {"h": 0, "p": 0}
    out = ""
    for c in pattern:
        seen[c] += 1
        out += letters[c][seen[c] % 6]
    return out


def pair_lambda(pr_same, penalty):
    """Karlin-Altschul lambda: the positive root of u e^x + (1 - u) e^(-penalty x) = 1."""

    def f(x):
        return pr_same * math.exp(x) + (1 - pr_same) * math.exp(-penalty * x) - 1

    return brentq(f, 0.05, 5)


FLIPPED = PATTERN[:12] + "p" + PATTERN[13:]
# Test, what differs, query residues the target lacks (from 0), target pattern, regions as (query
# start, query end, target start, chained), (K, lambda, target length, targets in the database),
# and the E-value the test expects.
CASES = [
    (
        "test_chain_regions_spans_a_one_residue_deletion",
        "target lacks query residue 10",
        [9],
        PATTERN[:9] + PATTERN[10:],
        [(0, 9, 0, True), (10, 25, 9, True)],
        (0.03, 0.5, 24, 100),
        0.5658688579486914,
    ),
    (
        "test_chain_regions_joins_one_diagonal_within_gap",
        "target residue 13 is polar, not hydrophobic",
        [],
        FLIPPED,
        [(0, 12, 0, True), (13, 25, 13, True)],
        (0.03, 0.5, 25, 100),
        0.6054523486544572,
    ),
    (
        "test_search_chains_regions_when_asked",
        "same two proteins as b, scored as in a real search",
        [],
        FLIPPED,
        [(0, 12, 0, True), (13, 25, 13, True)],
        (0.03, pair_lambda(314 / 625, 9), 25, 1),
        0.00012102587612153686,
    ),
    (
        "test_chain_regions_lets_the_closing_region_join_after_a_weak_end_is_dropped",
        "target lacks query residues 7 and 13; scored as if 25 residues long, as the test sets",
        [6, 12],
        PATTERN[:6] + PATTERN[7:12] + PATTERN[13:],
        [(3, 6, 3, False), (7, 12, 6, True), (13, 18, 11, True)],
        (0.584, 2.0, 25, 100),
        0.1047455418283133,
    ),
]


def row(ax, y, text, start, **kw):
    for i, c in enumerate(text):
        ax.text(start + i + 0.5, y, c, ha="center", va="center", **kw)


def draw(ax, letter, case):
    name, change, lacks, target, regions, (k, lam, n_t, n), expected = case
    query_raw, target_raw = residues(PATTERN), residues(target)
    cost = math.log(k * 25 * n_t)
    t = sum(lam * (b - a) - cost for a, b, _, chained in regions if chained)
    old, new = n * large_t_p(t, 2), n * exact_p(t, 2)
    assert math.isclose(new, expected, rel_tol=1e-9), (name, new, expected)
    print(f"{name}: t {t:.3f}, E {old:.6g} -> {new:.6g}")
    small = plt.rcParams["legend.fontsize"]
    mono = {"family": "monospace", "fontsize": small}
    row(ax, 4, query_raw, 0, **mono)
    row(ax, 3, PATTERN, 0, **mono)
    # Each target residue goes under the query residue it lines up with.
    columns = [i for i in range(len(PATTERN)) if i not in lacks]
    assert len(columns) == len(target), name
    for column, encoded, raw in zip(columns, target, target_raw):
        row(ax, 1, encoded, column, **mono)
        row(ax, 0, raw, column, **mono)
    for a, b, ta, chained in regions:
        length = b - a
        assert PATTERN[a:b] == target[ta : ta + length], (name, a, b)
        assert columns[ta : ta + length] == list(range(a, b)), (name, a, b)
        colour = CHAINED if chained else ALONE
        ax.add_patch(Rectangle((a, -0.5), length, 5, fc=colour, ec="none", zorder=0))
        row(ax, 2, "|" * length, a, **mono)
        same = sum(x == y for x, y in zip(query_raw[a:b], target_raw[ta : ta + length]))
        ax.text(
            (a + b) / 2,
            -1.1,
            f"query {a + 1}-{b}\ntarget {ta + 1}-{ta + length}\n{same} of {length} identical",
            ha="center",
            va="top",
            fontsize=5,  # two neighbouring short regions leave no room for more
            linespacing=1.1,
        )
    for y, label in ((4, "Query"), (3, "h/p"), (1, "h/p"), (0, "Target")):
        ax.text(-0.5, y, label, ha="right", va="center", fontsize=small)
    ax.text(0, 5.1, f"{name}\n{change}", va="bottom", fontsize=small)
    ax.text(
        26.5,
        2,
        f"Chain of 2 regions, summed score {t:.3f} nats, {n} target{'s' * (n > 1)}\n"
        f"Chain's E-value, kmerseek 0.6.1: {old:.4g}\nChain's E-value, this version: {new:.4g}",
        va="center",
        fontsize=small,
    )
    ax.set_xlim(-4, 45)
    ax.set_ylim(-4.2, 6.8)
    ax.axis("off")
    pf.panel_label(ax, letter)


def main():
    pf.use_style()
    fig, axs = pf.figure(pf.TWO_COLUMN_MM, 142, nrows=4)
    handles = [Rectangle((0, 0), 1, 1, fc=c, ec="none") for c in (CHAINED, ALONE)]
    handles.append(plt.Line2D([], [], color="black", marker="|", ls="", ms=5))
    handles.append(plt.Line2D([], [], ls=""))
    labels = [
        "matched region in the chain",
        "matched region written on its own",
        "same class, inside a matched region: h hydrophobic (AFGILMPVWY), p polar (CDEHKNQRST)",
        "nat: natural-log unit of score",
    ]
    fig.legend(handles, labels, loc="outside upper center", ncols=2, frameon=False)
    for ax, letter, case in zip(axs, "abcd", CASES):
        draw(ax, letter, case)
    pf.save(fig, sys.argv[1])


if __name__ == "__main__":
    main()
