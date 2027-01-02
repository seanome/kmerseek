"""Plot found / expected chance hits for each kmerseek alphabet, over MMseqs2 and DIAMOND in grey.

Usage: plot_other_tools.py other_tools.tsv at_each_score.tsv chosen_settings.tsv out_prefix \
    [nullomer_ksizes.tsv COLUMN]
The last two name the k-mer sizes; without them they are those of the first round.
Every kmerseek row is the first-ranked setting of choose_settings.py. Each dot is one
query set, all protein lengths together, in one of two E-value ranges.
"""

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pubfig as pf  # noqa: E402
from alphabet_order import draw_headings, in_order, layout  # noqa: E402

LIMIT = 1.25
LEFT = 0.02
TOOLS = [
    ("diamond_every_pair", "DIAMOND, every pair aligned"),
    ("mmseqs_every_pair", "MMseqs2, every pair aligned"),
    ("diamond_usual", "DIAMOND, usual fast search"),
    ("mmseqs_usual", "MMseqs2, usual fast search"),
    ("diamond_every_pair_plain", "DIAMOND, every pair, corrections off"),
    ("mmseqs_every_pair_plain", "MMseqs2, every pair, corrections off"),
]
# k-mer sizes of the first round of kmerseek searches, as in alphabet_order.py.
FIRST_ROUND_K = {
    "protein20": 5, "massspec18": 5, "uniprot18": 5, "hsdm17": 6, "wass14": 5,
    "mmseqs12": 6, "sdm12": 7, "funcgroups8": 9, "dayhoff6": 9,
    "aro_hyd_arg_chg_pol5": 11, "wwmj5": 9, "aro_hyd_chg_pol4": 11, "gbmr4": 10,
    "polarity4": 13, "hp_lehninger2": 15,
}  # fmt: skip


def read(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def tool_rows(path):
    table = {(r["setting"], r["query_kind"]): r for r in read(path) if r["group"] == "pooled"}
    kinds = sorted({kind for _, kind in table})
    return [
        (label, [(k, float(table[name, k][c])) for k in kinds
                 for c in ("reading_above_1", "reading_below_1")])
        for name, label in TOOLS
    ]  # fmt: skip


def kmerseek_rows(readings_path, chosen_path, ksizes):
    best = {r["alphabet"]: r for r in read(chosen_path) if r["rank"] == "1"}
    pooled = {}
    for r in read(readings_path):
        if r["group"] == "pooled":
            pooled.setdefault(r["setting"], []).append((r["query_kind"], float(r["reading"])))
    rows = []
    for alphabet in in_order(best):
        b, k = best[alphabet], ksizes[alphabet]
        name = ".".join([alphabet, b["lambda_rule"], b["k_from"], b["mask"]])
        rows.append((alphabet, k, pooled[name]))
    return rows


def span(rows):
    values = [value for _, dots in rows for _, value in dots]
    return min(values), max(values)


def draw_row(ax, y, dots, grey, seen):
    assert len(dots) == 8, dots
    for kind, value in dots:
        random, off = kind == "random on random", value < LEFT
        colour = pf.GREY if grey else pf.OKABE_ITO["blue" if random else "vermillion"]
        text = "random proteins" if random else "shuffled or reversed real proteins"
        text = f"kmerseek, {text}"
        label = None if grey or off or text in seen else text
        ax.plot(max(value, LEFT), y, "<" if off else ("o" if random else "D"), color=colour,
                ms=4 if random else 3.2, mew=0, alpha=0.85, zorder=3, clip_on=False, label=label)  # fmt: skip
        if label:
            seen.add(text)


def main(tools, readings, chosen, prefix, sizes=None, column=None):
    ksizes = FIRST_ROUND_K
    if sizes:
        ksizes = {r["alphabet"]: r[column] for r in read(sizes)}
    pf.use_style()
    every_pair, usual, plain = (tool_rows(tools)[i : i + 2] for i in (0, 2, 4))
    kmerseek = kmerseek_rows(readings, chosen, ksizes)
    heights, headings, end = layout({alphabet: 1 for alphabet, _, _ in kmerseek})
    fig, ax = pf.figure(pf.TWO_COLUMN_MM, 66 + 3.6 * end)
    ax.axvspan(*span(every_pair), color="#dcdcdc", lw=0, zorder=0,
               label="range of DIAMOND and MMseqs2, every pair aligned")  # fmt: skip
    ax.axvspan(*span(usual), color="#f0f0f0", lw=0, zorder=0,
               label="range of DIAMOND and MMseqs2, usual fast search")  # fmt: skip
    ax.axvline(1, color="black", lw=0.8, zorder=1, label="1 = E-values are right")
    ax.axvline(LIMIT, color=pf.OKABE_ITO["orange"], lw=1, ls="--", zorder=1, label="1.25 limit")
    ticks, labels, seen = [], [], set()
    for alphabet, k, dots in kmerseek:
        y = heights[alphabet][0]
        draw_row(ax, y, dots, False, seen)
        ticks.append(y)
        labels.append(f"{alphabet}, k = {k}")
    draw_headings(ax, headings)
    y = end + 0.5
    for group in (every_pair, usual, plain):
        for label, dots in group:
            draw_row(ax, y, dots, True, seen)
            ticks.append(y)
            labels.append(label)
            y += 1
        y += 0.8
    ax.plot([], [], "o", color=pf.GREY, ms=4, mew=0, label="DIAMOND or MMseqs2 (same shapes)")
    ax.plot([], [], "<", color="black", ms=4, mew=0, label=f"below {LEFT}")
    ax.set_xscale("log")
    ax.set_xlim(LEFT, 8)
    ax.set_xticks([0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5],
                  ["0.02", "0.05", "0.1", "0.2", "0.5", "1", "2", "5"])  # fmt: skip
    ax.minorticks_off()
    ax.set_yticks(ticks, labels)
    ax.set_ylim(y - 1.2, -0.5)
    ax.grid(axis="y", color="#c8c8c8", lw=0.3, zorder=0)
    ax.set_xlabel("Chance hits found / expected near E = 1 (below 1 = E-values too high, above 1 = too low)")
    pf.shared_legend(fig, ncol=3)
    pf.save(fig, prefix)


if __name__ == "__main__":
    main(*sys.argv[1:])
