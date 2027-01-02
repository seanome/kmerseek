"""Draw how often each 12-mer shared by CED-9 and BCL-2 occurs in the two proteins.

The figure explains the expected `std_abund` of the k = 12 case of
`test_calculate_similarity_bcl2_ced9` in `src/rust/search.rs`. It counts the k-mers from the
two FASTA files itself, so it also checks the value that kmerseek computes.

    python scripts/plot_shared_kmer_copies_bcl2_ced9.py
"""

from collections import defaultdict
from pathlib import Path
from statistics import fmean, pstdev

import pubfig as pf

ROOT = Path(__file__).resolve().parent.parent
FASTA = ROOT / "tests/testdata/fasta"
OUTPUT = ROOT / "docs/images/shared_kmer_copies_bcl2_ced9_hp_lehninger2_k12"
KSIZE = 12
HYDROPHOBIC = set("AFGILMPVWY")  # hp_lehninger2; the other ten amino acids are polar
OLD_STD = 0.099_913_156_735_681_66


def read_sequence(path):
    return "".join(x.strip() for x in path.read_text().splitlines() if not x.startswith(">"))


def kmer_starts(sequence):
    """Map each hydrophobic-polar k-mer to its 0-based start positions."""
    classes = "".join("h" if aa in HYDROPHOBIC else "p" for aa in sequence)
    starts = defaultdict(list)
    for i in range(len(classes) - KSIZE + 1):
        starts[classes[i : i + KSIZE]].append(i)
    return starts


def places(sequence, starts):
    return "  ".join(f"{i + 1:>3} {sequence[i : i + KSIZE]}" for i in starts)


def main():
    ced9, bcl2 = (read_sequence(FASTA / f"{name}.fasta") for name in ("ced9", "bcl2"))
    in_ced9, in_bcl2 = kmer_starts(ced9), kmer_starts(bcl2)
    shared = sorted(in_ced9.keys() & in_bcl2.keys(), key=lambda kmer: in_ced9[kmer][0])
    copies = [(len(in_ced9[k]) + len(in_bcl2[k])) / 2 for k in shared]
    mean, std = fmean(copies), pstdev(copies)
    print(f"{len(shared)} shared k-mers, mean {mean!r}, standard deviation {std!r}")

    pf.use_style()
    fig, (ax, text) = pf.figure(
        pf.ONE_COLUMN_MM, 100, nrows=2, gridspec_kw={"height_ratios": [1.25, 1]}
    )
    blue, red = pf.OKABE_ITO["blue"], pf.OKABE_ITO["vermillion"]
    ax.axhspan(mean - std, mean + std, color="#cfe3f1", lw=0,
               label=f"mean ± standard deviation ({std:.4f})")
    for sign in (-1, 1):
        ax.axhline(mean + sign * OLD_STD, color="black", ls=(0, (4, 3)), lw=0.8,
                   label=f"mean ± the old expected value ({OLD_STD:.4f})" if sign > 0 else None)
    for value, colour, marker, label in (
        (1.0, blue, "o", "once in each protein"),
        (1.5, red, "D", "twice in one protein, once in the other"),
    ):
        x = [i for i, c in enumerate(copies, 1) if c == value]
        ax.plot(x, [value] * len(x), marker, color=colour, ls="none", label=f"{label} ({len(x)})")
    ax.set(xlabel="Shared 12-mer, in order along CED-9", ylabel="Copies per protein, mean of the two",
           xlim=(0, len(shared) + 1), ylim=(0.8, 1.6), xticks=[1, 6, 12, 18, 24])
    pf.shared_legend(fig, ncol=1)

    text.axis("off")
    lines = []
    for kmer, count in zip(shared, copies):
        if count > 1:
            lines += [f"{kmer}   CED-9  {places(ced9, in_ced9[kmer])}",
                      f"{'':{KSIZE}}   BCL-2  {places(bcl2, in_bcl2[kmer])}", ""]
    text.text(0, 1, "The three 12-mers that one protein holds twice (h hydrophobic,\n"
              "p polar), with the start and residues of each copy:", va="top")
    text.text(0, 0.74, "\n".join(lines), va="top", family="Courier New", fontsize=5.5)
    pf.save(fig, OUTPUT, formats=("png",))


if __name__ == "__main__":
    main()
