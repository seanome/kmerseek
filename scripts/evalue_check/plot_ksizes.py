"""Draw which k-mer sizes of each alphabet are scored, submitted or not started.

Usage: plot_ksizes.py nullomer_ksizes.tsv at_each_score_uniref50_k.tsv \
    chosen_settings_human_to_swissprot_k.tsv out_prefix
"""

import csv
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pubfig as pf  # noqa: E402
from alphabet_order import draw_headings, layout  # noqa: E402

NOT_RUN = {"cys2"}  # the control; Olga dropped it on 27 December 2026
LOOK = {
    "scored": ("bluish_green", "o"),
    "not finished": ("orange", "s"),
    "not planned": (None, "x"),
}


def main(sizes, scores, chosen, prefix):
    with open(sizes, newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    with open(scores, newline="") as handle:
        scored = {r["setting"].split(".")[0] for r in csv.DictReader(handle, delimiter="\t")}
    with open(chosen, newline="") as handle:
        settings = Counter((r["alphabet"], int(r["ksize"])) for r in csv.DictReader(handle, delimiter="	"))
    pf.use_style()
    fig, ax = pf.figure(pf.TWO_COLUMN_MM, 115)
    heights, headings, end = layout({r["alphabet"]: 1 for r in rows})
    draw_headings(ax, headings)
    seen = {}
    for i, row in enumerate(rows):
        y = heights[row["alphabet"]][0]
        a, low, middle, high = row["alphabet"], *(int(row[c]) for c in ("human", "swissprot", "uniref50"))
        ax.plot([low, high], [y, y], color="#dddddd", lw=0.5, zorder=0)
        ax.plot([middle + 0.35] * 2, [y - 0.4, y + 0.4], color="black", lw=0.8, zorder=1,
                label=None if i else "Swiss-Prot minimum is left of this line")  # fmt: skip
        for k in range(low, high + 1):
            if settings[a, k] >= 11 or (k == high and a in scored):
                status = "scored"
            elif a in NOT_RUN or middle < k < high:
                status = "not planned"
            else:
                status = "not finished"
            colour, marker = LOOK[status]
            ax.plot(k, y, marker, ms=3.4, zorder=2, color=pf.OKABE_ITO.get(colour, pf.GREY),
                    mew=0.7 if marker == "x" else 0, label=None if status in seen else status)  # fmt: skip
            seen[status] = seen.get(status, 0) + 1
    print(seen)
    ax.set_yticks([ys[0] for ys in heights.values()], list(heights))
    ax.set_ylim(end - 0.6, -0.5)
    ax.set_xticks(range(4, 30, 2))
    ax.set_xlabel("k-mer size: from the first k missing from human (left) to the first missing from UniRef50 (right)")
    pf.shared_legend(fig)
    pf.save(fig, prefix)


if __name__ == "__main__":
    main(*sys.argv[1:])
