#!/usr/bin/env python3
"""Draw a pair of proteins that the Karlin-Altschul fit drops and one that it counts.

    python scripts/plot_pairs_the_fit_counts.py

With --ka-min-shared-kmers 2, a fit counts the regions of a pair only if the two proteins share at
least 2 k-mers. The proteins are from the 125 ribonuclease entries the tests use, the k-mers are
19-mers in hp_lehninger2. Prints how many pairs share at least 1 and at least 2, which the test
`fit_on_two_shared_kmers_drops_pairs_sharing_one` in src/rust/search.rs checks kmerseek against.
"""

import itertools
import sys
from pathlib import Path

import screed

sys.path.insert(0, str(Path(__file__).parent))

import pubfig as pf  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FASTA = (
    ROOT / "tests/testdata/fasta/ribonuclease_125_entries_uniprotkb_2026_09_17.fasta.gz"
)
OUT = (
    ROOT / "docs/images/ka_min_shared_kmers_which_pairs_ribonucleases_hp_lehninger2_k19"
)
K = 19
HYDROPHOBIC = "AFGILMPVWY"
EXAMPLES = (
    ("1 shared k-mer: not counted in the fit", "P84844", "P03950", "#D55E00"),
    ("2 shared k-mers: counted in the fit", "Q93091", "P03950", "#0072B2"),
)
PROTEINS = {
    "P84844": "green turtle RNase 1",
    "P03950": "human angiogenin",
    "Q93091": "human RNase K6",
}


def encode(sequence):
    return "".join("h" if residue in HYDROPHOBIC else "p" for residue in sequence)


def kmers(sequence):
    """Each encoded k-mer to its start positions."""
    encoded = encode(sequence)
    found = {}
    for start in range(len(encoded) - K + 1):
        found.setdefault(encoded[start : start + K], []).append(start)
    return found


def count_pairs(sequences):
    """Ordered pairs of different sequences sharing at least 1 and at least 2 k-mers."""
    sets = [kmers(sequence).keys() for sequence in set(sequences)]
    shared = [len(a & b) for a, b in itertools.permutations(sets, 2)]
    return sum(n >= 1 for n in shared), sum(n >= 2 for n in shared)


def shared_starts(query, target):
    """(start in the query, start in the target) of every k-mer both hold, in order."""
    query, target = kmers(query), kmers(target)
    both = query.keys() & target.keys()
    return sorted(p for kmer in both for p in itertools.product(query[kmer], target[kmer]))


def draw_proteins(ax, title, names, sequences, color):
    """Each protein as a line, its shared k-mers as boxes."""
    ax.set_title(title, loc="left")
    for y, name, sequence in zip((1, 0), names, sequences):
        ax.plot([1, len(sequence)], [y, y], color="black", lw=1, zorder=1)
        ax.text(-3, y, PROTEINS[name], ha="right", va="center")
    for starts in shared_starts(*sequences):
        for y, start in zip((1, 0), starts):
            box = (start + 1, y - 0.12), K, 0.24
            ax.add_patch(
                pf.plt.Rectangle(*box, fc=color, ec="white", lw=0.5, alpha=0.6)
            )
        middles = [start + 1 + K / 2 for start in starts]
        ax.plot(middles, (0.88, 0.12), color=color, lw=0.8)
    ax.set(ylim=(-0.4, 1.4), yticks=[], xlabel="residue")
    ax.spines[["left", "right", "top"]].set_visible(False)


def write_residues(ax, names, sequences):
    """The stretch the shared k-mers cover, residue by residue, and its encoded letters."""
    starts = shared_starts(*sequences)
    (q, t), (q_last, t_last) = starts[0], starts[-1]
    if q_last - q != t_last - t:
        raise ValueError(f"{names}: the shared k-mers are not on one diagonal")
    length = q_last - q + K
    query, target = sequences[0][q : q + length], sequences[1][t : t + length]
    same = [a == b for a, b in zip(query, target)]
    lines = [
        (PROTEINS[names[0]], f"{q + 1:>3} {query} {q + length}"),
        (f"{sum(same)} of {length} identical", "    " + "".join(" |"[s] for s in same)),
        (PROTEINS[names[1]], f"{t + 1:>3} {target} {t + length}"),
        ("both in hp_lehninger2", "    " + encode(query)),
    ]
    ax.set_axis_off()
    for y, (label, text) in enumerate(lines):
        row = {"va": "center", "transform": ax.transAxes}
        ax.text(0, 0.85 - 0.24 * y, label, ha="left", **row)
        ax.text(0.42, 0.85 - 0.24 * y, text, ha="left", family="monospace", **row)
    print("\n".join(f"{label:<24}{text}" for label, text in lines))


def main():
    with screed.open(str(FASTA)) as records:
        proteins = {r.name.split("|")[1]: r.sequence for r in records}
    at_least_1, at_least_2 = count_pairs(proteins.values())
    print(f"pairs sharing at least 1 k-mer: {at_least_1}, at least 2: {at_least_2}")

    pf.use_style()
    fig, axes = pf.figure(pf.TWO_COLUMN_MM, 72, nrows=2, ncols=2, height_ratios=(5, 3))
    for (top, bottom), (title, *names, color) in zip(axes.T, EXAMPLES):
        sequences = [proteins[name] for name in names]
        draw_proteins(top, title, names, sequences, color)
        write_residues(bottom, names, sequences)
    axes[0, 1].sharex(axes[0, 0])
    fig.suptitle(
        f"Box: a {K}-mer that both proteins hold when written in hp_lehninger2 "
        f"(h, hydrophobic: {HYDROPHOBIC}; p, polar: CDEHKNQRST).\n"
        "A line joins its place in one protein to its place in the other. "
        "Two boxes can overlap. Bar: the same residue in both."
    )
    pf.save(fig, str(OUT))


if __name__ == "__main__":
    main()
