"""Plot K from the formula beside K fitted, for all 12 settings of every alphabet.

Usage: plot_formula_vs_fitted.py nullomer_ksizes.tsv SCORES CHOSEN QUERY_KIND out_prefix
SCORES and CHOSEN come from choose_per_ksize.py. QUERY_KIND is one query set of SCORES, such as
"shuffled E. coli". One row is one alphabet at one k-mer size, from the first k missing from human
to the first missing from Swiss-Prot. One column is one lambda rule, with or without masking. Each
dot is all protein lengths together, in the range of E-values below 1. The drawings above the
columns show which residues each rule derives lambda from (`--pr-same-from`), and what masking
(`--seg-mask`) leaves out.
"""

import sys
from pathlib import Path as FilePath

import matplotlib.pyplot as plt
from fontTools.pens.recordingPen import RecordingPen
from fontTools.svgLib.path import parse_path
from matplotlib.path import Path

sys.path.insert(0, str(FilePath(__file__).resolve().parent.parent))
import pubfig as pf  # noqa: E402
from alphabet_order import draw_headings, in_order, layout  # noqa: E402
from plot_other_tools import LIMIT, read  # noqa: E402
from plot_per_ksize import spaced  # noqa: E402

LEFT, RIGHT = 0.05, 5
LAMBDA = r"$\lambda_{\mathrm{pair}}$"  # one lambda for each matched region of a protein pair
RULES = {
    "region-scaled": f"{LAMBDA} derived from matched region\nand both proteins",
    "region-length-scaled": f"{LAMBDA} derived from matched region and both\nproteins, which count less for long regions",
    "region-database": f"{LAMBDA} derived from matched region\nand database",
}
MASKS = (("plain", "no masking"), ("masked", "masked"))
USED, USED_LESS, UNUSED = "#009E73", "#A6DCCB", "#999999"  # green: lambda comes from these residues
# Outline of the "Masks" icon of Material Design, 24 x 24 with y downwards, from the package
# @mui/icons-material 6.4.0 (Masks.js, MIT licence).
MASKS_ICON = (
    "M19.5 6c-1.31 0-2.37 1.01-2.48 2.3-1.88-.5-2.84-1.8-5.02-1.8-2.19 0-3.14 1.3-5.02 1.8"
    "C6.87 7.02 5.81 6 4.5 6 3.12 6 2 7.12 2 8.5V9c0 6 3.6 7.81 6.52 7.98C9.53 17.62 10.72 18 12 18"
    "s2.47-.38 3.48-1.02C18.4 16.81 22 15 22 9v-.5C22 7.12 20.88 6 19.5 6m-16 3v-.5c0-.55.45-1 1-1"
    "s1 .45 1 1v3c0 1.28.38 2.47 1.01 3.48C4.99 14.27 3.5 12.65 3.5 9m17 0c0 3.65-1.49 5.27-3.01 5.98"
    ".64-1.01 1.01-2.2 1.01-3.48v-3c0-.55.45-1 1-1s1 .45 1 1zm-9.81 1.48c-.44.26-.96.56-1.69.76V10.2"
    "c.48-.17.84-.38 1.18-.58C10.72 9.3 11.23 9 12 9s1.27.3 1.8.62c.34.2.71.42 1.2.59v1.04"
    "c-.75-.21-1.26-.51-1.71-.78-.46-.27-.8-.47-1.29-.47s-.84.2-1.31.48"
)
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


def matched_pair(ax, x, region, whole, names=True):
    """The query and the target as lines, with the region where they match as a box on each."""
    for y, name in ((1.1, "query"), (0, "target")):
        ax.plot(x, [y, y], color=whole, lw=1.2, solid_capstyle="butt", zorder=1)
        ax.plot(region, [y, y], color=USED, lw=4, solid_capstyle="butt", zorder=2)
        if names:
            ax.text(x[0] - 0.04, y, name, ha="right", va="center", fontsize=5)


def rule_key(ax, rule):
    """Header over the two columns of a rule: its name, and what lambda is derived from."""
    ax.set_axis_off()
    ax.set_xlim(-0.75, 1.75)
    ax.set_ylim(-2.6, 8.4)
    ax.plot([-0.75, 1.75], [-2.4, -2.4], color="black", lw=0.8, clip_on=False)
    ax.text(0.5, 7.5, rule, ha="center", va="baseline", fontsize=7, fontweight="bold")
    for y, line in zip((6.0, 4.7), RULES[rule].split("\n"), strict=True):
        ax.text(0.5, y, line, ha="center", va="baseline", fontsize=6)
    if rule == "region-scaled":
        matched_pair(ax, (0, 1.1), (0.4, 0.7), USED)
        labels = {0.55: ("matched region", "whole proteins count")}
    elif rule == "region-length-scaled":
        matched_pair(ax, (-0.4, 0.5), (-0.05, 0.13), USED)
        matched_pair(ax, (0.75, 1.65), (0.88, 1.52), USED_LESS, names=False)
        labels = {
            0.05: ("short matched region", "whole proteins count"),
            1.2: ("long matched region", "whole proteins count less"),
        }
    else:
        matched_pair(ax, (-0.4, 0.5), (-0.1, 0.2), UNUSED)
        for i, end in enumerate((1.6, 1.3, 1.5, 1.15)):
            ax.plot([0.8, end], [1.3 - 0.5 * i] * 2, color=USED, lw=1.2, solid_capstyle="butt")
        labels = {
            0.05: ("matched region", "rest of proteins not used"),
            1.2: ("database", "all its proteins count"),
        }
    for x, (above, below) in labels.items():
        ax.text(x, 2.2, above, ha="center", va="baseline", fontsize=5)
        ax.text(x, -1.7, below, ha="center", va="baseline", fontsize=5)


def icon(outline):
    """An SVG outline as a matplotlib path centred on 0, y upwards."""
    pen = RecordingPen()
    parse_path(outline, pen)
    codes = {"moveTo": Path.MOVETO, "lineTo": Path.LINETO, "curveTo": Path.CURVE4, "qCurveTo": Path.CURVE3}
    points, kinds = [], []
    for name, args in pen.value:
        if name in ("closePath", "endPath"):
            points.append(points[-1])
            kinds.append(Path.CLOSEPOLY)
        else:
            points += args
            kinds += [codes[name]] * len(args)
    return Path([(x - 12, 12 - y) for x, y in points], kinds)


def mask_key(ax, mask, text):
    """Title of one column, and a protein whole or with its repetitive stretch left out."""
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.text(0.5, 0.95, text, ha="center", va="top", fontsize=6)
    for x in ((0.2, 0.45), (0.65, 0.8)) if mask == "masked" else ((0.2, 0.8),):
        ax.plot(x, [0.12, 0.12], color="black", lw=1.2, solid_capstyle="butt")
    if mask == "masked":
        ax.plot([0.24], [0.68], marker=icon(MASKS_ICON), ms=9, color="black", mew=0, clip_on=False)
        ax.plot([0.45, 0.65], [0.12, 0.12], color="black", lw=1.2, ls=(0, (0.6, 0.8)))


def panels():
    """The figure, and its six panels under the headers of the rules and of masking."""
    fig = plt.figure(figsize=(pf.TWO_COLUMN_MM / 25.4, 170 / 25.4), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.01, wspace=0)
    grid = fig.add_gridspec(3, len(WIDTHS), width_ratios=WIDTHS, height_ratios=(0.165, 0.028, 1))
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
    ax.plot([], [], color=USED, lw=4, label="matched region")
    ax.plot([], [], color=USED, lw=1.2, label=f"green: {LAMBDA} derived from these residues")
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
