"""Plot found / expected chance hits of the best setting of each alphabet at each k-mer size.

Usage: plot_per_ksize.py other_tools.tsv SCORES CHOSEN out_prefix
SCORES and CHOSEN come from choose_per_ksize.py. Each dot is one query set, all protein lengths
together, in one of two E-value ranges. Filled marks: the setting passes. Open marks: it does not.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pubfig as pf  # noqa: E402
from alphabet_order import draw_headings, layout  # noqa: E402
from plot_other_tools import LIMIT, read, span, tool_rows  # noqa: E402

LEFT, RIGHT = 0.05, 2.2
GAP = 0.6  # rows of white space between two alphabets, so the k-mer sizes of one sit together
K_WORDS = {"closed-form": "K from the formula", "fitted": "K fitted"}


def spaced(heights, headings, end, gap=GAP):
    """The result of `layout`, with `gap` more rows of space after every alphabet."""
    before = [min(ys) for ys in heights.values()]
    moved = {a: [y + gap * i for y in ys] for i, (a, ys) in enumerate(heights.items())}
    headings = [(y + gap * sum(b < y for b in before), name) for y, name in headings]
    return moved, headings, end + gap * len(heights)


def best_rows(scores_path, chosen_path):
    pooled = {}
    for r in read(scores_path):
        if r["group"] == "pooled":
            dot = (r["query_kind"], float(r["reading"]))
            pooled.setdefault((r["ksize"], r["setting"]), []).append(dot)
    out = {}
    for b in read(chosen_path):
        if b["rank"] == "1":
            name = ".".join([b["alphabet"], b["lambda_rule"], b["k_from"], b["mask"]])
            out.setdefault(b["alphabet"], []).append((b, pooled[b["ksize"], name]))
    return {a: sorted(v, key=lambda pair: int(pair[0]["ksize"])) for a, v in out.items()}


def draw(ax, y, best, dots, seen):
    assert len(dots) == 8, dots
    for kind, value in dots:
        assert value < RIGHT, (best["alphabet"], value)
        off = value < LEFT
        random = kind == "random on random"
        colour = pf.OKABE_ITO["blue" if random else "vermillion"]
        text = "random proteins" if random else "shuffled or reversed real proteins"
        passes = best["passes"] == "yes"
        marker = "<" if off else ("o" if random else "D")
        ax.plot(max(value, LEFT), y, marker, clip_on=False, ms=4 if random else 3.2, zorder=3,
                color=colour, mfc=colour if passes else "white", mew=0 if passes else 0.8,
                alpha=0.85 if passes else 1, label=None if text in seen or off or not passes else text)  # fmt: skip
        if passes and not off:
            seen.add(text)
    above = int(best["above_limit"])
    note = "" if passes else f"; {above} of 40 readings above {LIMIT}"
    mask = ", masked" if best["mask"] == "masked" else ""
    ax.text(1.01, y, f"{best['lambda_rule']}, {K_WORDS[best['k_from']]}{mask}{note}",
            transform=ax.get_yaxis_transform(), va="center", ha="left")  # fmt: skip


def main(tools, scores, chosen, prefix):
    rows = best_rows(scores, chosen)
    heights, headings, end = spaced(*layout({a: len(v) for a, v in rows.items()}))
    count = sum(map(len, rows.values()))
    pf.use_style()
    fig, ax = pf.figure(pf.TWO_COLUMN_MM, min(34 + 4.1 * count, 170))
    ax.axvspan(*span(tool_rows(tools)[:2]), color="#dcdcdc", lw=0, zorder=0,
               label="range of DIAMOND and MMseqs2, every pair aligned")  # fmt: skip
    ax.axvline(1, color="black", lw=0.8, zorder=1, label="1 = E-values are right")
    ax.axvline(LIMIT, color=pf.OKABE_ITO["orange"], lw=1, ls="--", zorder=1, label="1.25 limit")
    ticks, labels, seen = [], [], set()
    for alphabet, ys in heights.items():
        for y, (best, dots) in zip(ys, rows[alphabet], strict=True):
            draw(ax, y, best, dots, seen)
            ticks.append(y)
            labels.append(f"{alphabet}, k = {best['ksize']}")
    draw_headings(ax, headings)
    ax.plot([], [], "D", color="black", mfc="white", mew=0.8, ms=3.2,
            label="open = more than 2 of 40 readings above 1.25")  # fmt: skip
    ax.plot([], [], "<", color="black", mfc="white", mew=0.8, ms=4, label=f"below {LEFT}")
    ax.set_xscale("log")
    ax.set_xlim(LEFT, RIGHT)
    ax.set_xticks([0.05, 0.1, 0.2, 0.5, 1, 2], ["0.05", "0.1", "0.2", "0.5", "1", "2"])
    ax.minorticks_off()
    ax.set_yticks(ticks, labels)
    ax.set_ylim(end - 0.6, -0.5)
    ax.grid(axis="y", color="#c8c8c8", lw=0.3, zorder=0)
    ax.set_xlabel("Chance hits found / expected near E = 1\n(below 1 = E-values too high, above 1 = too low)")
    pf.shared_legend(fig, ncol=3)
    pf.save(fig, prefix)
    print(count, "rows")


if __name__ == "__main__":
    main(*sys.argv[1:])
