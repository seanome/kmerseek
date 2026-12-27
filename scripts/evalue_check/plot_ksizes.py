"""Draw which k-mer sizes of each alphabet are scored, submitted or not started.

Usage: plot_ksizes.py nullomer_ksizes.tsv at_each_score_uniref50_k.tsv \
    human_to_swissprot_k_groups.txt out_prefix [ALPHABET ... held back]
"""

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pubfig as pf  # noqa: E402

LOOK = {
    "scored": ("bluish_green", "o"),
    "searches submitted": ("blue", "D"),
    "waiting for a first run": ("orange", "s"),
    "not planned": (None, "x"),
}


def main(sizes, scores, groups, prefix, *held):
    with open(sizes, newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    with open(scores, newline="") as handle:
        scored = {r["setting"].split(".")[0] for r in csv.DictReader(handle, delimiter="\t")}
    extra = {tuple(line.split()) for line in Path(groups).read_text().splitlines()}
    pf.use_style()
    fig, ax = pf.figure(pf.TWO_COLUMN_MM, 115)
    seen = {}
    for y, row in enumerate(rows):
        a, low, middle, high = row["alphabet"], *(int(row[c]) for c in ("human", "swissprot", "uniref50"))
        ax.plot([low, high], [y, y], color="#dddddd", lw=0.5, zorder=0)
        ax.plot([middle + 0.35] * 2, [y - 0.4, y + 0.4], color="black", lw=0.8, zorder=1,
                label=None if y else "Swiss-Prot minimum is left of this line")  # fmt: skip
        for k in range(low, high + 1):
            if k == high and a in scored:
                status = "scored"
            elif k > middle:
                status = "not planned"
            elif k > low and a in held:
                status = "waiting for a first run"
            else:
                assert k == low or (a, str(k)) in extra or (a, k) == ("hp_lehninger2", 23), (a, k)
                status = "searches submitted"
            colour, marker = LOOK[status]
            ax.plot(k, y, marker, ms=3.4, zorder=2, color=pf.OKABE_ITO.get(colour, pf.GREY),
                    mew=0.7 if marker == "x" else 0, label=None if status in seen else status)  # fmt: skip
            seen[status] = seen.get(status, 0) + 1
    print(seen)
    ax.set_yticks(range(len(rows)), [r["alphabet"] for r in rows])
    ax.set_ylim(len(rows) - 0.4, -0.6)
    ax.set_xticks(range(4, 30, 2))
    ax.set_xlabel("k-mer size: from the first k missing from human (left) to the first missing from UniRef50 (right)")
    pf.shared_legend(fig)
    pf.save(fig, prefix)


if __name__ == "__main__":
    main(*sys.argv[1:])
