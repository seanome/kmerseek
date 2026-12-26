"""Reading the tables, placing marks and keeping count of every drawn value, for S1 to S7."""

import csv
import math
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import style
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, NullLocator
from matplotlib.transforms import Affine2D

ROOT = Path(__file__).resolve().parent.parent
TABLES = ROOT / "tables"
FIGURES = ROOT / "figures"
MAIN = "found_over_expected_all_runs.csv"
PART_B = "part_b_found_over_expected.csv"
DRAWS = "experiment-critic/found_over_expected_under_other_draws.csv"
OVERVIEW = "comparisons/overview_by_setting_query_kind_rule_fit.csv"

LOW, HIGH = 0.1, 4
TICKS = (0.1, 0.25, 0.5, 0.8, 1, 1.25, 2, 4)
BAND_FROM, BAND_TO, LIMIT = 0.8, 1.25, 1.25
RATIO = "found over expected (ratio)"
CUTOFF = "E-value cutoff (expected chance regions)"
LENGTH = "query length (residues)"
CUTOFFS = (100, 10, 1, 0.1)
GROUPS = ("under 150", "150-299", "300-499", "500+")
GROUP_LABELS = ("<150", "150–299", "300–499", "500+")

DECEMBER = {"hp_lehninger2": "HP", "gbmr4": "gbmr4", "protein20": "protein20"}
BASE = {
    "HP": "base.hp_lehninger2.yeast_shuffled.sub8.ecoli",
    "gbmr4": "base.gbmr4.yeast_shuffled.sub16.ecoli",
    "protein20": "base.protein20.yeast_shuffled.ecoli",
}
# Calibration: number, name, {alphabet: ((mark, search), ...)}
CALIBRATIONS = [
    (1, "default", {a: (("default", s),) for a, s in BASE.items()}),
    (2, "fit on shuffled sequences", {
        "HP": (("shuffled fit", "shuffledfit.hp_lehninger2.yeast_shuffled.sub8.ecoli"),)}),
    (3, "closed form", {
        "protein20": (("closed", "kak093.protein20.yeast_shuffled.ecoli"),)}),
    (4, "the rule `pair`", {
        "HP": (("pair", "pairrule.hp_lehninger2.yeast_shuffled.sub8.ecoli"),),
        "gbmr4": (("pair", "pairrule.gbmr4.yeast_shuffled.sub32.ecoli"),),
        "protein20": (("pair", "pairrule.protein20.yeast_shuffled.ecoli"),
                      ("closed pair", "pairrule093.protein20.yeast_shuffled.ecoli"))}),
    (5, "the rule `region-scaled`", {
        "HP": (("scaled", "regionscaled.hp_lehninger2.yeast_shuffled.sub8.ecoli"),),
        "gbmr4": (("scaled", "regionscaled.gbmr4.yeast_shuffled.sub32.ecoli"),),
        "protein20": (("closed scaled",
                       "regionscaled093.protein20.yeast_shuffled.ecoli"),)}),
    (6, "one shared k-mer", {
        "HP": (("one k-mer", "mink1.hp_lehninger2.yeast_shuffled.sub8.ecoli"),),
        "gbmr4": (("one k-mer", "mink1.gbmr4.yeast_shuffled.sub16.ecoli"),),
        "protein20": (("one k-mer", "mink1.protein20.yeast_shuffled.ecoli"),)}),
]
# The three calibrations whose flags live on other branches; `fit` is their name in part B.
NEW = {
    "--ka-constants": (8, "automatic closed form", "auto"),
    "--ka-area": (9, "search area by score length", "area"),
    "--ka-min-shared-kmers": (10, "fit with the search's k-mer filter", "filter"),
}


@dataclass(frozen=True)
class Value:
    """One found-over-expected value with its counts and the file it came from."""

    ratio: float
    found: float = math.nan
    expected: float = math.nan
    queries: float = math.nan
    source: str = ""
    low: float = math.nan
    high: float = math.nan

    def range(self):
        """Approximate 95% range from counting noise, or the table's own range."""
        if not math.isnan(self.low):
            return self.low, self.high
        if math.isnan(self.found):
            return None
        spread = 1.96 * math.sqrt(self.found)
        return (self.found - spread) / self.expected, (self.found + spread) / self.expected

    def text(self):
        few = f" ({self.found:.0f})" if self.found <= 10 else ""
        return f"{self.ratio:.2f}{few}"


def code(words):
    """Words between backticks set in the code font."""
    def set_code(match):
        parts = [p.replace("_", r"\_") for p in match[1].split("-")]
        return "-".join(rf"$\mathtt{{{p}}}$" for p in parts)
    return re.sub(r"`([^`]+)`", set_code, words)


def read(name, **options):
    if name.endswith(".tsv"):
        options.setdefault("sep", "\t")
    return pd.read_csv(TABLES / name, **options)


def read_optional(name):
    return read(name) if (TABLES / name).exists() else pd.DataFrame()


_main, _part_b, _draws, _overview = (
    read(MAIN), read_optional(PART_B), read(DRAWS), read(OVERVIEW))


def one(frame, what):
    if len(frame) != 1:
        raise LookupError(f"{what}: {len(frame)} rows, expected 1")
    return frame.iloc[0]


def _value(row, source):
    return Value(row.found_over_expected, row.pairs_found, row.pairs_expected,
                 row.n_queries, f"{source}, {row.stem}")


def december(stem, cutoff, group="all"):
    d = _main
    pick = (d.stem == stem) & np.isclose(d.cutoff, cutoff) & (d.query_length_group == group)
    return _value(one(d[pick], (stem, cutoff, group)), MAIN)


def part_b(alphabet, run, cutoff, group="all", fit="default fit"):
    """A value measured by this pull request, or None where there is none."""
    d = _part_b
    if d.empty:
        return None
    pick = ((d.alphabet == alphabet) & (d.run == run) & np.isclose(d.cutoff, cutoff)
            & (d.query_length_group == group) & (d.fit == fit))
    return _value(one(d[pick], (alphabet, run, cutoff)), PART_B) if pick.any() else None


def part_b_alphabets():
    """Alphabets of alphabets.csv that were not measured on 25 December 2026."""
    names = read("alphabets.csv")
    return [(r.alphabet, int(r.k)) for r in names.itertuples()
            if r.alphabet not in DECEMBER]


def why_not(alphabet, run):
    """Short reason after 'not measured', from part_b_not_run.csv."""
    d = read_optional("part_b_not_run.csv")
    if d.empty:
        return ""
    d = d[(d.alphabet == alphabet) & (d.run == run) & (d.fit == "default fit")]
    return d.iloc[0].short_reason if len(d) else ""


def draws(alphabet, cutoff):
    """The default search scored with the fits of seeds 2, 3 and 4 (computed)."""
    d = _draws
    d = d[(d.search == BASE[alphabet]) & np.isclose(d.cutoff, cutoff)
          & d.refit.isin(["seed2", "seed3", "seed4"])]
    return [(r.refit[-1], Value(r.found_over_expected, r.found_pairs, r.expected_pairs,
                                r.queries, f"{DRAWS}, {r.search}, {r.refit}"))
            for r in d.itertuples()]


def step_factor(run):
    """What right E-values would read for protein20 with the closed form (computed)."""
    d = _overview
    row = one(d[(d.run == run) & d.query_kind.str.startswith("shuffled, other species")
                & (d.queries_to_targets == "yeast → E. coli")], run)
    return Value(row.model_step_factor, source=f"{OVERVIEW}, {run}, model_step_factor")


def new_calibrations():
    """The calibrations of NEW whose branch is in the repository."""
    d = read_optional("new_calibrations.csv")
    exists = set() if d.empty else set(d[d.exists == "yes"].flag)
    return [NEW[flag] for flag in NEW if flag in exists]


def series(alphabet):
    """(calibration number, name, mark, value getter) for every joined series of one panel."""
    out = []
    for number, name, searches in CALIBRATIONS:
        for mark, stem in searches.get(alphabet, ()):
            out.append((number, name, mark,
                        lambda c, g="all", s=stem: december(s, c, g)))
    code = next(k for k, v in DECEMBER.items() if v == alphabet)
    for number, name, mark in new_calibrations():
        if part_b(code, "base", 10, fit=name):
            out.append((number, name, mark,
                        lambda c, g="all", n=name: part_b(code, "base", c, g, n)))
    return out


class Sheet:
    """One figure: placed axes, the marks used (for the key), and a list of drawn values."""

    def __init__(self, name, height):
        if height > style.MAX_HEIGHT:
            raise ValueError(f"{name} is {height} inches high")
        style.use()
        self.name, self.height = name, height
        self.fig = plt.figure(figsize=(style.WIDTH, height))
        self.used, self.rows, self.edges = [], [], {}
        self.flat_draws = False  # True when draws are short level lines, not upright ones

    def axes(self, left, top, width, height):
        """Axes by inches from the left and the top edge."""
        return self.fig.add_axes([left / style.WIDTH, 1 - (top + height) / self.height,
                                  width / style.WIDTH, height / self.height])

    def text(self, left, top, words, **options):
        options = {"ha": "left", "va": "top"} | options
        return self.fig.text(left / style.WIDTH, 1 - top / self.height, words, **options)

    def title(self, words):
        self.text(0.08, 0.06, f"{self.name}. {words}", font=style.heading(style.TITLE_SIZE))

    def panel(self, left, top, letter, words, font=None):
        """Panel letter and title; `font` sets the title in another font than the letter."""
        options = {"va": "baseline"}
        if font is None:
            self.text(left, top - 0.03, f"{letter}  {words}", font=style.heading(), **options)
        else:
            self.text(left, top - 0.03, letter, font=style.heading(), **options)
            self.text(left + 0.14, top - 0.03, words, font=font, **options)

    def use(self, *names):
        self.used += [n for n in names if n not in self.used]

    def ratio_axis(self, ax, along="y", labels=TICKS, title=True, lines=True):
        """The found-over-expected axis every figure shares: log, 0.1 to 4, band and lines."""
        is_y = along == "y"
        axis = ax.yaxis if is_y else ax.xaxis
        (ax.set_yscale if is_y else ax.set_xscale)("log")
        (ax.set_ylim if is_y else ax.set_xlim)(LOW, HIGH)
        axis.set_major_locator(FixedLocator(TICKS))
        axis.set_minor_locator(NullLocator())
        axis.set_major_formatter(lambda v, _: f"{v:g}" if any(
            math.isclose(v, t) for t in labels) else "")
        if lines:
            span, line = (ax.axhspan, ax.axhline) if is_y else (ax.axvspan, ax.axvline)
            span(BAND_FROM, BAND_TO, zorder=0, **style.BAND[0])
            line(1, zorder=0.5, **style.LINES["one"][0])
            line(LIMIT, zorder=0.6, **style.LINES["limit"][0])
            self.use("band", "one", "limit")
        if title:
            (ax.set_ylabel if is_y else ax.set_xlabel)(RATIO)

    def mark(self, ax, kind, place, value, along="y", where="", show_range=True,
             edge_text="outside"):
        """Draw one value at `place` on the other axis.

        A value off the axis goes to the edge with an arrow and its number: outside the axes,
        inside them, or (None) printed elsewhere by the caller.
        """
        look = style.MARKS[kind][0]
        self.use(kind)

        def xy(v):
            return (place, v) if along == "y" else (v, place)

        limits = value.range() if show_range else None
        if limits and value.found > 0:
            low, high = (min(max(v, LOW), HIGH) for v in limits)
            if high > low:
                (x0, y0), (x1, y1) = xy(low), xy(high)
                ax.plot([x0, x1], [y0, y1], zorder=2, solid_capstyle="butt",
                        **style.LINES["range"][0] | {"color": look["color"]})
                self.use("range")
        shown = min(max(value.ratio, LOW), HIGH)
        x, y = xy(shown)
        printed = "yes" if edge_text is None or shown != value.ratio else ""
        self.rows.append((where, kind, value, printed))
        if kind == "draw" and along == "y":
            look = look | {"marker": "_"}
            self.flat_draws = True
        ax.plot([x], [y], zorder=1.5 if kind == "draw" else 3, clip_on=False, **look)
        if value.ratio > LIMIT and kind not in ("draw", "formula"):
            ax.plot([x], [y], zorder=2.8, clip_on=False, **style.RING[0])
            self.use("ring")
        if shown != value.ratio:
            sign = 1 if value.ratio > HIGH else -1
            step = (0, sign) if along == "y" else (sign, 0)
            ax.annotate("", xy=[7 * d for d in step], xycoords=OffsetFrom(ax, x, y),
                        xytext=(x, y), textcoords="data", annotation_clip=False,
                        arrowprops=dict(arrowstyle="-|>", mutation_scale=4, shrinkA=2,
                                        shrinkB=0, lw=style.THIN, color=look["color"]))
            if edge_text == "inside" and step[0]:
                ax.annotate(value.text(), xy=(x, y), xytext=[-4 * d for d in step],
                            textcoords="offset points", va="center",
                            ha="left" if step[0] < 0 else "right")
            elif edge_text == "inside":
                ax.annotate(f"{value.ratio:.2f}", xy=(x, y), xytext=[-4 * d for d in step],
                            textcoords="offset points", ha="center", rotation=90,
                            va="bottom" if step[1] < 0 else "top")
            elif edge_text and step == (0, -1):
                self.edges.setdefault((ax, x), []).append(value.text())
            elif edge_text:
                ax.annotate(value.text(), xy=(x, y), xytext=[8 * d for d in step],
                            textcoords="offset points", annotation_clip=False,
                            ha={0: "center", 1: "left"}[step[0]],
                            va={0: "center", 1: "bottom"}[step[1]])

    def edge_numbers(self, pad, rotation=0):
        """Print the numbers of values below an axis under their arrows.

        `pad` (points) moves the tick labels of that row of axes down to make room.
        """
        for axes in {ax for ax, _ in self.edges}:
            row = sorted((x, ", ".join(w)) for (ax, x), w in self.edges.items() if ax is axes)
            points = [axes.transData.transform((x, LOW))[0] * 72 / self.fig.dpi for x, _ in row]
            spots = list(points)
            for _ in range(200):  # push neighbouring numbers apart to 9 points
                for i in range(len(spots) - 1):
                    short = 9 - (spots[i + 1] - spots[i])
                    if short > 0:
                        spots[i] -= short / 2
                        spots[i + 1] += short / 2
            if not rotation:  # level numbers have room right under their arrows
                for x, words in row:
                    axes.annotate(words, xy=(x, LOW), xytext=(0, -8), ha="center", va="top",
                                  textcoords="offset points", annotation_clip=False)
                continue
            for (x, words), at, spot in zip(row, points, spots):
                axes.annotate(words, xy=(0, -8), xycoords=OffsetFrom(axes, x, LOW),
                              xytext=(spot - at, -16), textcoords=OffsetFrom(axes, x, LOW),
                              ha="center", va="top", annotation_clip=False, rotation=rotation,
                              arrowprops=dict(arrowstyle="-", lw=style.JOIN, color=style.GREY,
                                              shrinkA=0, shrinkB=0))
        for ax, _ in self.edges:
            for other in self.fig.axes:
                if abs(other.get_position().y0 - ax.get_position().y0) < 1e-6:
                    other.tick_params(axis="x", pad=pad)
        self.edges = {}

    def join(self, ax, points, kind, dashed=False):
        """A thin line through marks of one search."""
        colour = style.MARKS[kind][0]["color"]
        look = style.LINES["closed line"][0] if dashed else dict(color=colour)
        ax.plot([p[0] for p in points], [min(max(p[1], LOW), HIGH) for p in points],
                zorder=1.2, **look | {"lw": style.JOIN})

    def not_measured(self, ax, reason="", height=0.5, across=0.5):
        ax.text(across, height, style.NOT_MEASURED + (f"\n({reason})" if reason else ""),
                transform=ax.transAxes, ha="center", va="center", color=style.GREY)
        self.use("not measured")

    def key(self, top, columns=3, labels=None, left=0.08, extra=()):
        """The key of the marks this figure uses, placed above the panels."""
        labels = labels or {}
        handles = []
        order = [*style.MARKS, "range", "closed line", "fitted line", "ring", "band", "one",
                 "limit", "dotted", "dagger", "not measured"]
        for name in [n for n in order if n in self.used]:
            if name in style.MARKS:
                look, words = style.MARKS[name]
                if name == "draw" and self.flat_draws:
                    look = look | {"marker": "_"}
                handle = Line2D([], [], **look)
            elif name in style.LINES:
                look, words = style.LINES[name]
                handle = Line2D([], [], **look)
            elif name == "ring":
                handle, words = Line2D([], [], **style.RING[0]), style.RING[1]
            elif name in ("band", "dotted"):
                look, words = style.BAND if name == "band" else style.DOTTED
                handle = Patch(**look)
            elif name == "dagger":
                handle = Line2D([], [], ls="none")
                words = f"{style.DAGGER} measured by this pull request"
            else:
                handle = Line2D([], [], ls="none")
                words = "not measured: no search, or no default calibration"
            handles.append((handle, labels.get(name, words)))
        self.key_words = [w for _, w in handles]
        self.fig.legend(
            [h for h, _ in handles], [code(w) for _, w in handles], loc="upper left",
            bbox_to_anchor=(left / style.WIDTH, 1 - top / self.height), ncols=columns,
            frameon=False, borderaxespad=0, borderpad=0, handlelength=1.8,
            handletextpad=0.5, columnspacing=1.2, labelspacing=0.35)

    def save(self):
        FIGURES.mkdir(exist_ok=True)
        for ending, date in (("pdf", "CreationDate"), ("svg", "Date"), ("png", None)):
            options = {"metadata": {date: None}} if date else {}
            self.fig.savefig(FIGURES / f"{self.name}.{ending}", **options)
        plt.close(self.fig)
        out = TABLES / "drawn_values"
        out.mkdir(exist_ok=True)
        (out / f"{self.name}.key.txt").write_text("\n".join(self.key_words) + "\n")
        with open(out / f"{self.name}.csv", "w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(["place", "mark", "drawn", "pairs_found", "pairs_expected",
                             "queries", "printed", "read_from"])
            for where, kind, v, *printed in self.rows:
                counts = ["" if math.isnan(n) else f"{n:.6g}" if n < 1e6 else f"{n:.0f}"
                          for n in (v.found, v.expected, v.queries)]
                writer.writerow([where, kind, f"{v.ratio:.6g}", *counts, *(printed or [""]),
                                 v.source])


class OffsetFrom:
    """Coordinates in points from a data position, for annotate's xycoords."""

    def __init__(self, ax, x, y):
        self.ax, self.x, self.y = ax, x, y

    def __call__(self, renderer):
        px, py = self.ax.transData.transform((self.x, self.y))
        return Affine2D().scale(renderer.points_to_pixels(1)).translate(px, py)


def cutoff_axis(ax, title=True):
    """E-value cutoffs 100, 10, 1, 0.1 from left to right, evenly spaced (a log axis)."""
    ax.set_xlim(-0.5, 3.5)
    ax.set_xticks(range(4), [f"{c:g}" for c in CUTOFFS])
    if title:
        ax.set_xlabel(CUTOFF)


def length_axis(ax, title=True, borders=False):
    """The four length groups; with `borders` the ticks are the lengths between two groups."""
    ax.set_xlim(-0.5, 3.5)
    if borders:
        ax.set_xticks([0.5, 1.5, 2.5], ["150", "300", "500"])
    else:
        ax.set_xticks(range(4), GROUP_LABELS)
    if title:
        ax.set_xlabel(LENGTH)


def check(figure, what, value):
    """Print one check number of section 7."""
    print(f"{figure}|{what}|{value}")

