#!/usr/bin/env python3
"""Draw two real regions whose ends rounding would move, with the walk that sets each end.

The regions `test_rounding_does_not_move_the_ends_of_real_regions` in src/rust/search.rs
asserts, both between BCL-2-like test proteins, 0-based and end exclusive:

- BNI3L against BNIP3 (protein20, k=5, mismatch penalty 0.142, give-up margin 0.568):
  four mismatches in a row drop the score by exactly the margin.
- MCL1 against FBX10 (hp_lehninger2, k=19, penalty 1.4, margin 8): 7 matches and 5
  mismatches add exactly 0, so the score only climbs back to its best.

Replays the walk to the left of each seed with `plot_xdrop_walk.walk`, with and without the
allowance for rounding.

    python scripts/plot_extension_rounding.py \
        --output docs/images/extension_rounding_bni3l_bnip3_mcl1_fbx10
"""

import argparse
import gzip
import sys
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import matplotlib.pyplot as plt  # noqa: E402
import pubfig as pf  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

from plot_xdrop_walk import SCORE_ROUNDING, walk  # noqa: E402

FASTA = Path(__file__).parents[1] / (
    "tests/testdata/fasta/bcl2_first25_uniprotkb_accession_O43236_OR_accession_2025_02_06.fasta.gz"
)
HYDROPHOBIC = "AFGILMPVWY"  # hp_lehninger2; the other ten residues are polar
KEPT = pf.OKABE_ITO["bluish_green"]
TOO_FAR = pf.OKABE_ITO["vermillion"]
SEED_SHOWN = 4  # residues of the seed drawn at the right edge


@dataclass
class Case:
    query: str
    target: str
    seed: tuple  # (query start, query end, target start)
    alphabet: str
    ksize: int
    penalty: float
    margin: float
    title: str

    def encode(self, sequence):
        if self.alphabet == "protein20":
            return sequence
        return "".join("h" if residue in HYDROPHOBIC else "p" for residue in sequence)


CASES = [
    Case("BNI3L_HUMAN", "BNIP3_HUMAN", (67, 83, 39), "protein20", 5, 0.142, 0.568,
         "A drop equal to the margin does not end the region"),
    Case("MCL1_HUMAN", "FBX10_HUMAN", (171, 195, 319), "hp_lehninger2", 19, 1.4, 8.0,
         "A score equal to the best does not lengthen the region"),
]


def read_proteins():
    proteins, name = {}, None
    with gzip.open(FASTA, "rt") as lines:
        for line in lines:
            if line.startswith(">"):
                name = line.split()[0].split("|")[2]
                proteins[name] = ""
            else:
                proteins[name] += line.strip()
    return proteins


def left_walk(case, proteins, rounding=SCORE_ROUNDING):
    """(first query position kept, steps) of the walk to the left of the seed."""
    query, target = (case.encode(proteins[name]) for name in (case.query, case.target))
    start, _, target_start = case.seed
    pairs = zip(range(start - 1, -1, -1), range(target_start - 1, -1, -1))
    kept, steps = walk(query, target, pairs, case.penalty, case.margin, rounding=rounding)
    return start - kept, steps


def draw_letters(ax, case, proteins, first):
    """The residues of both proteins, and for a reduced alphabet their classes."""
    start, _, target_start = case.seed
    offset = target_start - start
    query, target = proteins[case.query], proteins[case.target]
    encoded = case.encode(query), case.encode(target)
    reduced = case.alphabet != "protein20"
    names = [case.query.split("_")[0], case.target.split("_")[0]]
    labels = [names[0], "class", "", "class", names[1]] if reduced else [names[0], "", names[1]]
    for qi in range(first, start + SEED_SHOWN):
        ti = qi + offset
        bar = "|" if encoded[0][qi] == encoded[1][ti] else "x"
        middle = [encoded[0][qi], bar, encoded[1][ti]] if reduced else [bar]
        for row, letter in enumerate([query[qi], *middle, target[ti]]):
            ax.text(qi, -row, letter, ha="center", va="center", family="monospace")
    ax.set_yticks([-row for row in range(len(labels))], labels)
    ax.set_ylim(-4.6, 0.6)
    ax.tick_params(length=0, labelbottom=False)
    for spine in ax.spines.values():
        spine.set_visible(False)


def draw_score(ax, case, proteins):
    """The running score, its give-up line, and the region's start with and without the fix."""
    right, steps = left_walk(case, proteins)
    wrong, _ = left_walk(case, proteins, rounding=0.0)
    seed_edge = case.seed[0] - 0.5
    xs = [seed_edge] + [qi for qi, _, _ in steps]
    scores = [0.0] + [score for _, _, score in steps]
    best = [max(scores[: n + 1]) for n in range(len(scores))]
    ax.plot(xs, scores, color="black", zorder=3)
    for x, before, score in zip(xs[1:], scores, scores[1:]):
        ax.plot(x, score, "o" if score > before else "x", color="black", zorder=4)
    ax.plot(xs, [b - case.margin for b in best], "--", color=pf.GREY)
    ax.set_xlabel(f"Position in {case.query.split('_')[0]}, 0-based (the search walks right to left)")
    ax.set_ylabel("Running score")
    low = min(min(scores), -case.margin)
    span = max(scores) - low
    ax.set_ylim(low - 0.08 * span, max(scores) + 0.42 * span)
    for height, first, color, style, text in (
        (0.30, right, KEPT, "-", f"region starts at {right}"),
        (0.14, wrong, TOO_FAR, ":", f"if rounding decided: {wrong}"),
    ):
        y = max(scores) + height * span
        ax.plot([first - 0.5, case.seed[0] + SEED_SHOWN], [y, y], style, color=color, lw=2)
        ax.text(first - 0.5, y + 0.03 * span, text, va="bottom")
    return right, wrong


def draw(proteins):
    pf.use_style()
    widths = [len(left_walk(case, proteins)[1]) + SEED_SHOWN for case in CASES]
    fig, axes = pf.figure(
        pf.TWO_COLUMN_MM, 88, nrows=2, ncols=2, sharex="col",
        gridspec_kw={"height_ratios": [1, 2.4], "width_ratios": widths},
    )
    for (letters, score), case in zip(axes.T, CASES):
        first = left_walk(case, proteins)[1][-1][0]
        draw_letters(letters, case, proteins, first)
        letters.set_title(
            f"{case.title}\n{case.alphabet}, k={case.ksize}, "
            f"penalty {case.penalty:g}, margin {case.margin:g}"
            + ("" if case.alphabet == "protein20" else f"; h = {HYDROPHOBIC}, p = the rest"),
            loc="left",
        )
        draw_score(score, case, proteins)
        for ax in (letters, score):
            ax.axvspan(case.seed[0] - 0.5, case.seed[0] + SEED_SHOWN, color="#e6e6e6", lw=0, zorder=0)
        score.set_xlim(first - 1, case.seed[0] + SEED_SHOWN)
    fig.legend(
        handles=[
            Line2D([], [], color="black", label="running score"),
            Line2D([], [], color="black", marker="o", ls="", label="match (same class): +1"),
            Line2D([], [], color="black", marker="x", ls="", label="mismatch: minus the penalty"),
            Line2D([], [], color=pf.GREY, ls="--", label="best score minus the margin"),
            Patch(color="#e6e6e6", label="exact seed (first 4 residues)"),
            Line2D([], [], color=KEPT, lw=2, label="region kmerseek reports"),
            Line2D([], [], color=TOO_FAR, ls=":", lw=2, label="region if rounding decided"),
        ],
        loc="outside upper center", ncol=4,
    )
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--output", required=True, help="path without extension")
    args = parser.parse_args()
    fig = draw(read_proteins())
    pf.save(fig, args.output, formats=("png", "svg"))
    plt.close(fig)


if __name__ == "__main__":
    main()
