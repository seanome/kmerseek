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
    ("shares 1 k-mer: dropped", "P84844", "P03950", "#D55E00"),
    ("shares 2 k-mers: counted", "Q93091", "P03950", "#0072B2"),
)
PROTEINS = {
    "P84844": "green turtle RNase 1",
    "P03950": "human angiogenin",
    "Q93091": "human RNase K6",
}


def kmers(sequence):
    """Each encoded k-mer to its start positions."""
    encoded = "".join("h" if residue in HYDROPHOBIC else "p" for residue in sequence)
    found = {}
    for start in range(len(encoded) - K + 1):
        found.setdefault(encoded[start : start + K], []).append(start)
    return found


def count_pairs(sequences):
    """Ordered pairs of different sequences sharing at least 1 and at least 2 k-mers."""
    sets = [kmers(sequence).keys() for sequence in set(sequences)]
    shared = [len(a & b) for a, b in itertools.permutations(sets, 2)]
    return sum(n >= 1 for n in shared), sum(n >= 2 for n in shared)


def draw(ax, title, names, sequences, color):
    ax.set_title(title, loc="left", color=color)
    for y, name, sequence in zip((1, 0), names, sequences):
        ax.plot([1, len(sequence)], [y, y], color="black", lw=1, zorder=1)
        ax.text(-3, y, PROTEINS[name], ha="right", va="center")
    query, target = map(kmers, sequences)
    for kmer in query.keys() & target.keys():
        for starts in itertools.product(query[kmer], target[kmer]):
            for y, start in zip((1, 0), starts):
                box = (start + 1, y - 0.12), K, 0.24
                ax.add_patch(
                    pf.plt.Rectangle(*box, fc=color, ec="white", lw=0.5, alpha=0.6)
                )
            middles = [start + 1 + K / 2 for start in starts]
            ax.plot(middles, (0.88, 0.12), color=color, lw=0.8)
    ax.set(ylim=(-0.4, 1.4), yticks=[], xlabel="residue")
    ax.spines[["left", "right", "top"]].set_visible(False)


def main():
    with screed.open(str(FASTA)) as records:
        proteins = {r.name.split("|")[1]: r.sequence for r in records}
    at_least_1, at_least_2 = count_pairs(proteins.values())
    print(f"pairs sharing at least 1 k-mer: {at_least_1}, at least 2: {at_least_2}")

    pf.use_style()
    fig, axes = pf.figure(pf.TWO_COLUMN_MM, 45, ncols=2, sharex=True)
    for ax, (title, *names, color) in zip(axes, EXAMPLES):
        draw(ax, title, names, [proteins[name] for name in names], color)
    fig.suptitle(
        f"Boxes: k-mers both proteins hold (hp_lehninger2, k = {K}; "
        f"hydrophobic {HYDROPHOBIC}, polar CDEHKNQRST). Two boxes can overlap.",
        fontsize=6,
    )
    pf.save(fig, str(OUT))


if __name__ == "__main__":
    main()
