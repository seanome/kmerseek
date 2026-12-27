"""Plot K from the formula beside K fitted, for all 12 settings of every alphabet.

Usage: plot_formula_vs_fitted.py nullomer_ksizes.tsv SCORES CHOSEN QUERY_KIND out_prefix
SCORES and CHOSEN come from choose_per_ksize.py. QUERY_KIND is one query set of SCORES, such as
"shuffled E. coli". One row is one alphabet at one k-mer size, from the first k missing from human
to the first missing from Swiss-Prot. One column is one lambda rule, with or without masking. Each
dot is all protein lengths together, in the range of E-values below 1. The drawings above the
columns show which residues each rule works lambda out from (`--pr-same-from`), and what masking
(`--seg-mask`) leaves out.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import matplotlib.pyplot as plt  # noqa: E402
import pubfig as pf  # noqa: E402
from alphabet_order import draw_headings, in_order, layout  # noqa: E402
from plot_other_tools import LIMIT, read  # noqa: E402
from plot_per_ksize import spaced  # noqa: E402

LEFT, RIGHT = 0.05, 5
RULES = {
    "region-scaled": "the matched region and\nboth whole proteins",
    "region-length-scaled": "the same, but the whole proteins\ncount less in a longer region",
    "region-database": "the matched region and\nthe whole database",
}
MASKS = (("plain", "no masking"), ("masked", "masked"))
USED, USED_LESS, UNUSED = "#009E73", "#A6DCCB", "#999999"  # green: lambda comes from these residues
WIDTHS = (1, 1, 0.22, 1, 1, 0.22, 1, 1)  # two columns per rule, and a gap between rules
KS = (("closed-form", "blue", "K from the formula"), ("fitted", "vermillion", "K fitted"))
DATABASES = {"random on random": "random queries, random database"}


def pairs(sizes):
    """{alphabet: [k, ...]} from the first k missing from human to that of Swiss-Prot."""
    ks = {r["alphabet"]: list(range(int(r["human"]), int(r["swissprot"]) + 1)) for r in sizes}
    return {alphabet: ks[alphabet] for alphabet in in_order(ks)}


def key(row):
    return row["alphabet"], int(row["ksize"]), row["lambda_rule"], row["mask"], row["k_from"]


def readings(rows, query_kind):
    out = {}
    for r in rows:
        if (r["query_kind"], r["range"], r["group"]) == (query_kind, "below 1", "pooled"):
            alphabet, rule, k_from, mask = r["setting"].split(".")
            out[alphabet, int(r["ksize"]), rule, mask, k_from] = float(r["reading"])
    if not out:
        raise ValueError(f"no readings for {query_kind!r}")
    return out


def draw(ax, y, dots):
    """`dots` is [(reading, colour, passes, is the best of the 12)]."""
    inside = [min(max(value, LEFT), RIGHT) for value, *_ in dots]
    ax.plot(inside, [y] * len(inside), color="#999999", lw=0.6, zorder=1)
    for x, (value, colour, passes, best) in zip(inside, dots, strict=True):
        marker = "<" if value < LEFT else (">" if value > RIGHT else "o")
        ax.plot(x, y, marker, ms=3.2, color=colour, mfc=colour if passes else "white", mew=0.7,
                zorder=3, clip_on=False)  # fmt: skip
        if best:
            ax.plot(x, y, "o", ms=6, mfc="none", mec="black", mew=0.7, zorder=4, clip_on=False)


def protein(ax, y, colour, x=(0, 1), region=None):
    """A protein as a line, with the matched region as a box."""
    ax.plot(x, [y, y], color=colour, lw=1.2, solid_capstyle="butt", zorder=1)
    if region:
        ax.plot(region, [y, y], color=USED, lw=4, solid_capstyle="butt", zorder=2)


def rule_key(ax, rule):
    """Header over the two columns of a rule: its name, and what lambda is worked out from."""
    ax.set_axis_off()
    ax.set_xlim(-0.75, 1.75)
    ax.set_ylim(-1.9, 5.6)
    ax.plot([-0.75, 1.75], [-1.7, -1.7], color="black", lw=0.8, clip_on=False)
    ax.text(0.5, 5.4, rule, ha="center", va="top", fontsize=7, fontweight="bold")
    ax.text(0.5, 3.9, RULES[rule], ha="center", va="top", fontsize=6)
    if rule == "region-length-scaled":
        protein(ax, 0.7, USED, (-0.55, 0.4), (-0.2, 0.0))
        protein(ax, -0.5, USED, (-0.55, 0.4), (-0.2, 0.0))
        protein(ax, 0.7, USED_LESS, (0.6, 1.55), (0.75, 1.4))
        protein(ax, -0.5, USED_LESS, (0.6, 1.55), (0.75, 1.4))
        return
    whole = USED if rule == "region-scaled" else UNUSED
    x, region = ((0, 1), (0.35, 0.65)) if rule == "region-scaled" else ((-0.55, 0.4), (-0.2, 0.1))
    protein(ax, 0.7, whole, x, region)
    protein(ax, -0.5, whole, x, region)
    if rule == "region-database":
        for i, end in enumerate((1.5, 1.2, 1.4, 1.05)):
            protein(ax, 1.0 - 0.6 * i, USED, (0.65, end))


def mask_key(ax, mask, text):
    """Title of one column, and a protein whole or with its repetitive stretch left out."""
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.text(0.5, 0.95, text, ha="center", va="top", fontsize=6)
    for x in ((0.2, 0.45), (0.65, 0.8)) if mask == "masked" else ((0.2, 0.8),):
        ax.plot(x, [0.12, 0.12], color="black", lw=1.2, solid_capstyle="butt")
    if mask == "masked":
        ax.plot([0.45, 0.65], [0.12, 0.12], color="black", lw=1.2, ls=(0, (0.6, 0.8)))


def panels():
    """The figure, and its six panels under the headers of the rules and of masking."""
    fig = plt.figure(figsize=(pf.TWO_COLUMN_MM / 25.4, 170 / 25.4), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.01, wspace=0)
    grid = fig.add_gridspec(3, len(WIDTHS), width_ratios=WIDTHS, height_ratios=(0.105, 0.028, 1))
    axs = []
    for i, rule in enumerate(RULES):
        rule_key(fig.add_subplot(grid[0, 3 * i : 3 * i + 2]), rule)
        for j, (mask, text) in enumerate(MASKS):
            mask_key(fig.add_subplot(grid[1, 3 * i + j]), mask, text)
            axs.append(fig.add_subplot(grid[2, 3 * i + j], sharey=axs[0] if axs else None))
            axs[-1].tick_params(labelleft=len(axs) == 1)
    return fig, axs


def legend(ax):
    for _, colour, text in KS:
        ax.plot([], [], "o", ms=3.2, color=pf.OKABE_ITO[colour], label=text)
    ax.plot([], [], "o", ms=3.2, color="black", mew=0.7, label="filled: at most 2 of 40 readings above 1.25")
    ax.plot([], [], "o", ms=3.2, color="black", mfc="white", mew=0.7, label="open: more than 2 above 1.25")
    ax.plot([], [], "o", ms=6, mfc="none", mec="black", mew=0.7, label="ringed: best of those scored in this row")
    ax.plot([], [], color="black", lw=0.8, label="1 = E-values are right")
    ax.plot([], [], color=pf.OKABE_ITO["orange"], lw=1, ls="--", label="1.25 limit")
    ax.plot([], [], "<", ms=3.2, color="black", mew=0, label=f"below {LEFT} (points right: above {RIGHT})")
    ax.plot([], [], color=USED, lw=4, label="matched region, in two proteins (lines)")
    ax.plot([], [], color=USED, lw=1.2, label="green: lambda is worked out from these residues")
    ax.plot([], [], color=USED_LESS, lw=1.2, label="pale green: these count less")
    ax.plot([], [], color=UNUSED, lw=1.2, label="grey: not used")
    ax.plot([], [], color="black", lw=1.2, ls=(0, (0.6, 0.8)), label="masked: repetitive stretch left out")


def main(sizes, scores, chosen, query_kind, prefix):
    rows = pairs(read(sizes))
    values = readings(read(scores), query_kind)
    verdicts = {key(r): (r["passes"] == "yes", r["rank"] == "1") for r in read(chosen)}
    heights, headings, end = spaced(*layout({a: len(ks) for a, ks in rows.items()}))
    pf.use_style()
    fig, axs = panels()
    legend(axs[0])
    drawn = 0
    for ax, (rule, mask) in zip(axs, [(r, m) for r in RULES for m, _ in MASKS], strict=True):
        ax.axvline(1, color="black", lw=0.8, zorder=0)
        ax.axvline(LIMIT, color=pf.OKABE_ITO["orange"], lw=1, ls="--", zorder=0)
        for alphabet, ks in rows.items():
            for y, k in zip(heights[alphabet], ks, strict=True):
                found = [((alphabet, k, rule, mask, name), colour) for name, colour, _ in KS]
                dots = [(values[n], pf.OKABE_ITO[c], *verdicts[n]) for n, c in found if n in values]
                draw(ax, y, dots)
                drawn += len(dots)
                if not dots:
                    ax.text(0.5, y, "no score yet", transform=ax.get_yaxis_transform(), ha="center",
                            va="center", fontsize=5, color="#5a5a5a",
                            bbox={"fc": "white", "ec": "none", "pad": 0.4})  # fmt: skip
        ax.set_xscale("log")
        ax.set_xlim(LEFT, RIGHT)
        ax.set_xticks([0.1, 0.5, 1, 3], ["0.1", "0.5", "1", "3"])
        ax.minorticks_off()
        ax.grid(axis="y", color="#c8c8c8", lw=0.3, zorder=0)
    draw_headings(axs[0], headings)
    axs[0].set_yticks([y for ys in heights.values() for y in ys],
                      [f"{a}, k = {k}" for a, ks in rows.items() for k in ks], fontsize=5.5)  # fmt: skip
    axs[0].set_ylim(end - 0.6, -0.5)
    searched = DATABASES.get(query_kind, f"{query_kind} queries, E. coli database")
    fig.supxlabel(f"Chance pairs found / expected at E-values below 1 ({searched})", fontsize=7)
    pf.shared_legend(fig, ncol=3)
    pf.save(fig, prefix)
    assert drawn == len(values), (drawn, len(values))
    print(drawn, "dots,", sum(map(len, rows.values())), "rows")


if __name__ == "__main__":
    main(*sys.argv[1:])
