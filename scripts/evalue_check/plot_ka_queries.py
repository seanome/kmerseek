#!/usr/bin/env python3
"""Draw found over promised at E <= 1 for fits on 200 and on 1,000 database proteins.

    python scripts/evalue_check/plot_ka_queries.py docs/validation/ka_queries \
        --out docs/images/ka_queries_200_vs_1000_ecoli_yeast

Reads ecoli/ and yeast/ below the first folder, written by ka_queries_tables.py. The queries are
shuffled E. coli proteins, so every pair found is chance and 1 is right.
"""

import argparse
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib  # noqa: E402

matplotlib.use("Agg")  # the same files with and without a screen

import pubfig as pf  # noqa: E402
from alphabet_order import draw_headings, layout  # noqa: E402
from ka_queries_tables import LIMIT, SIZES  # noqa: E402
from matplotlib.legend_handler import HandlerTuple  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import MultipleLocator  # noqa: E402
from matplotlib.transforms import ScaledTranslation  # noqa: E402

# Not the two colours of plot_min_shared_kmers.py, which mean 1 and 2 shared k-mers.
COLORS = {200: pf.OKABE_ITO["reddish_purple"], 1000: pf.OKABE_ITO["bluish_green"]}
FILLS = {200: COLORS[200], 1000: "white"}
MARKERS = {"E. coli": "o", "yeast": "s"}
QUERIES = "shuffled E. coli"
AXIS = (-0.05, 1.35)
# Readings closer than this, at the same score, would hide each other: about the height of a mark.
OVERLAP = 0.04
FOUND = "pairs found / pairs promised at E ≤ 1"
TITLE = (
    "kmerseek; each mark is one draw of the database proteins fitted\n"
    "queries: shuffled E. coli proteins, so every pair is chance"
)
# The classes in src/rust/alphabets.rs.
CLASSES = {
    "funcgroups8": "GVALI, ST, CM, FY, WHP, NQ, DE, KR",
    "gbmr4": "ADKERNTSQ, YFLIVMCWH, G, P",
    "hp_lehninger2": "AFGILMPVWY hydrophobic, CDEHKNQRST polar",
}
DASHES = (0, (4, 3))
SHIFT_PT = 4  # the width of a mark


def row_label(alphabet, k):
    return f"{alphabet}, k = {k}"


def rows(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def readings(folder, database):
    """{(alphabet, k, fitted proteins): [found over promised of draws 1, 2, 3]}"""
    out = {
        (r["alphabet"], int(r["k"]), int(r["fitted_proteins"])): [
            float(x) for x in r["draws"].split()
        ]
        for r in rows(folder / "readings.tsv")
        if r["database"] == database and r["queries"] == QUERIES and float(r["cutoff"]) == 1
    }
    if not out:
        raise ValueError(f"{folder} has no readings on {database}")
    outside = [v for values in out.values() for v in values if not AXIS[0] < v < AXIS[1]]
    if outside:
        raise ValueError(f"{folder}: {outside} would not be on the axis {AXIS}")
    return out


def lowest_scores(folder, database):
    """{(alphabet, k, fitted proteins): [lowest score fitted of draws 1, 2, 3]}"""
    out = defaultdict(dict)
    for r in rows(folder / "fits.tsv"):
        if r["database"] == database:
            key = (r["alphabet"], int(r["k"]), int(r["fitted_proteins"]))
            out[key][int(r["draw"])] = float(r["lowest_score"])
    return {key: [value for _, value in sorted(v.items())] for key, v in out.items()}


def heights(settings):
    """({(alphabet, k, fitted proteins): height}, group headings, height below the last row)"""
    count = Counter(alphabet for alphabet, _ in settings)
    by_alphabet, headings, bottom = layout({a: n * len(SIZES) for a, n in count.items()})
    free = {alphabet: iter(ys) for alphabet, ys in by_alphabet.items()}
    return {(a, k, n): next(free[a]) for a, k in settings for n in SIZES}, headings, bottom


def mark(database, size):
    return {"marker": MARKERS[database], "color": COLORS[size], "mfc": FILLS[size], "ls": "none"}


def draw_rows(ax, values, database, ys):
    for (alphabet, k, size), v in values.items():
        y = ys[alphabet, k, size]
        # One line per draw, so equal draws do not hide each other.
        ax.plot(v, [y - 0.25, y, y + 0.25], **mark(database, size))
    ax.set_title(f"{database} database")
    ax.set_xlabel(FOUND)
    ax.set_xlim(AXIS)


def side_by_side(points):
    """Each point with a shift in marker widths, so that no mark hides another."""
    groups = []
    for point in sorted(points):
        last = groups[-1][-1] if groups else None
        if last and last[0] == point[0] and point[1] - last[1] < OVERLAP:
            groups[-1].append(point)
        else:
            groups.append([point])
    return [(*p, i - (len(g) - 1) / 2) for g in groups for i, p in enumerate(g)]


def score_points(panels, alphabet, k):
    """[(lowest score fitted, reading, fitted proteins, database)] of every draw."""
    return [
        (x, y, size, database)
        for database, (values, scores) in panels.items()
        for size in SIZES
        for x, y in zip(scores[alphabet, k, size], values[alphabet, k, size], strict=True)
    ]


def score_limits(points):
    return min(p[0] for p in points) - 0.5, max(p[0] for p in points) + 0.5


def draw_scores(ax, points, title):
    for x, y, size, database, shift in side_by_side(points):
        offset = ScaledTranslation(shift * SHIFT_PT / 72, 0, ax.figure.dpi_scale_trans)
        ax.plot(x, y, transform=ax.transData + offset, **mark(database, size))
    ax.set_xlim(score_limits(points))
    ax.xaxis.set_major_locator(MultipleLocator(1))
    ax.xaxis.set_minor_locator(MultipleLocator(0.5))
    ax.set_title(title)
    ax.set_xlabel("lowest score fitted (nats)")


def draw_limits(line):
    line(1, color="black", zorder=0)
    line(LIMIT, color="black", ls=DASHES, zorder=0)


def legend(fig, alphabets):
    grey = "#555555"
    of_size = {
        size: tuple(Line2D([], [], **mark(database, size)) for database in MARKERS)
        for size in SIZES
    }
    entries = {
        "fitted on 200 database proteins, the default": of_size[200],
        "fitted on 1,000 database proteins": of_size[1000],
        "E. coli database": Line2D([], [], ls="none", marker=MARKERS["E. coli"], color=grey),
        "yeast database": Line2D([], [], ls="none", marker=MARKERS["yeast"], color=grey),
        "1: found = promised": Line2D([], [], color="black"),
        "1.25: the limit set for this work": Line2D([], [], color="black", ls=DASHES),
    }
    title = "\n".join([TITLE, *(f"{a}: {CLASSES[a]}" for a in alphabets)])
    fig.legend(entries.values(), entries.keys(), loc="outside upper center", ncol=3, title=title,
               handlelength=2, handler_map={tuple: HandlerTuple(ndivide=None)})  # fmt: skip


def figure(tables):
    panels = {
        database: (readings(tables / name, database), lowest_scores(tables / name, database))
        for name, database in (("ecoli", "E. coli"), ("yeast", "yeast"))
    }
    ecoli, yeast = (values for values, _ in panels.values())
    if ecoli.keys() != yeast.keys():
        raise ValueError("ecoli/ and yeast/ do not hold the same alphabets and k")
    settings = list(dict.fromkeys((alphabet, k) for alphabet, k, _ in ecoli))
    ys, headings, bottom = heights(settings)

    pf.use_style()
    fig, whole = pf.figure(pf.TWO_COLUMN_MM, 140)
    whole.remove()
    top, lower = fig.subfigures(2, 1, height_ratios=(1.15, 1))
    a, b = top.subplots(1, 2, sharey=True)
    a.set_yticks([ys[key] for key in ecoli], [f"{row_label(a_, k)}: {n:,}" for a_, k, n in ecoli])
    a.set_ylim(bottom, -0.6)
    draw_headings(a, headings)
    for ax, (database, (values, _)) in zip((a, b), panels.items(), strict=True):
        ax.grid(axis="y")
        draw_limits(ax.axvline)
        draw_rows(ax, values, database, ys)
    points = {setting: score_points(panels, *setting) for setting in settings}
    # One scale for all: a mark moved aside stays nearest to its own score.
    ranges = [high - low for low, high in map(score_limits, points.values())]
    below = lower.subplots(1, len(settings), sharey=True, squeeze=False, width_ratios=ranges)[0]
    for ax, (alphabet, k) in zip(below, settings, strict=True):
        draw_limits(ax.axhline)
        draw_scores(ax, points[alphabet, k], row_label(alphabet, k))
    below[0].set_ylim(AXIS)
    below[0].set_ylabel(FOUND.replace(" at", "\nat"))
    for ax, letter in zip((a, b, *below), "abcdefghijklmnopqrstuvwxyz"):
        pf.panel_label(ax, letter)
    legend(fig, dict.fromkeys(alphabet for alphabet, _ in settings))
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("tables", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    pf.save(figure(args.tables), str(args.out))


if __name__ == "__main__":
    main()
