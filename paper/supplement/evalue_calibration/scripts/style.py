"""Figure key. Apply the supplement's type and size requirements over Nature defaults."""

from pathlib import Path
import sys
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

sys.path.insert(0, str(Path("../../../.agents/skills/publication-figures").resolve()))
import pubfig

pubfig.use_style()
for path in Path("fonts").rglob("*.ttf"):
    fm.fontManager.addfont(path)


def family(name, fallback):
    try:
        fm.findfont(name, fallback_to_default=False)
    except ValueError:
        return fallback
    return name


head = family("Fraunces", "DejaVu Serif")
mono = family("Fantasque Sans Mono", "DejaVu Sans Mono")
body = family("Source Sans 3", "DejaVu Sans")
black, grey, teal, pale, red, indigo = (
    "#111111",
    "#6B6B6B",
    "#12766A",
    "#BBBBBB",
    "#B2182B",
    "#5247B5",
)
plt.rcParams.update(
    {
        "font.family": body,
        "font.size": 7,
        "axes.titlesize": 9,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "pdf.fonttype": 42,
        "axes.labelpad": 6,
        "axes.grid": False,
        "savefig.bbox": None,
        "text.color": black,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.constrained_layout.use": False,
    }
)
key = {
    "base": ("o", black, "default"),
    "pairrule": ("s", black, "the rule pair"),
    "regionscaled": ("^", black, "the rule region-scaled"),
    "mink1": ("P", black, "one shared k-mer"),
    "shuffledfit": ("o", teal, "fit on shuffled sequences"),
    "kak093": ("o", grey, "closed form"),
    "pairrule093": ("s", grey, "closed form, pair"),
    "regionscaled093": ("^", grey, "closed form, region-scaled"),
    "area": ("o", "#3B8FC2", "search area by score length †"),
    "filter": ("o", "#8C5A2B", "fit with the search's k-mer filter †"),
    "auto": ("o", grey, "automatic closed form †"),
    "draw": ("|", black, "calibration draws"),
    "model": ("o", grey, "whole-score expectation"),
    "ring": ("o", red, "above 1.25"),
}


def mark(t):
    sym, col, _ = key[t]
    return dict(
        marker=sym,
        color=col,
        mec=black if t == "auto" else col,
        mfc="none" if t in ("model", "ring") else col,
        mew=0.85 if t in ("auto", "draw", "model", "ring") else 0.4,
        ms=7 if t == "ring" else 5 if t == "draw" else 3.6,
        ls="none",
    )


def line(col, ls="-", **kw):
    return Line2D([], [], color=col, ls=ls, lw=0.75, **kw)


def legend(f, rows):
    for i, row in enumerate(rows):
        handles = []
        labels = []
        for item in row:
            if isinstance(item, tuple):
                h, l = item
            else:
                h, l = Line2D([], [], **mark(item)), key[item][-1]
            handles.append(h)
            labels.append(l)
        f.legend(
            handles,
            labels,
            loc="upper left",
            bbox_to_anchor=(0.018, 1 - (0.36 + i * 0.185) / f.get_figheight()),
            ncol=len(row),
            frameon=False,
            handlelength=1.55,
            handletextpad=0.35,
            columnspacing=1.05,
            borderaxespad=0,
            borderpad=0,
        )


refs = [
    (Patch(fc=pale, alpha=0.3), "0.80–1.25"),
    (line(pale), "1.00"),
    (line(red, "--"), "limit 1.25"),
]
noise = (line(black, marker="o", ms=3), "computed 95% range")
join = (line(black, marker="o", ms=3), "same search")
fit = (line(indigo), "computed default fit")
formula = (line(grey, "--"), "computed closed form")
dots = (Patch(fc="none", ec=pale, hatch="...."), "incomplete counts")


def label(t, s):
    return Line2D([], [], **mark(t)), s


def page(title, h):
    f = plt.figure(figsize=(7, h))
    f.text(0.02, 1 - 0.22 / h, title, fontfamily=head, fontsize=12)
    return f


def title(ax, s):
    ax.set_title(s, fontfamily=head, loc="left", pad=6, linespacing=1.5)


def note(ax, x, y, s, **kw):
    ax.text(x, y, s, ha="center", va="center", color=grey, **kw)


def rule(f, y):
    f.add_artist(
        Line2D([0.02, 0.98], [y, y], transform=f.transFigure, color=pale, lw=0.6)
    )


ticks = [0.1, 0.25, 0.5, 0.8, 1, 1.25, 2, 4]
ratio = "Found over expected (ratio)"


def scale(ax, axis="y", show=True):
    dim = getattr(ax, axis + "axis")
    getattr(ax, "set_" + axis + "scale")("log")
    getattr(ax, "set_" + axis + "lim")(0.1, 4)
    getattr(ax, "ax" + ("v" if axis == "x" else "h") + "span")(
        0.8, 1.25, fc=pale, alpha=0.3, zorder=-3
    )
    draw = getattr(ax, "ax" + ("v" if axis == "x" else "h") + "line")
    draw(1, c=pale, lw=0.65, zorder=-2)
    draw(1.25, c=red, ls="--", lw=0.6, zorder=-1)
    dim.set_ticks(ticks if show else [], labels=[str(t) for t in ticks] if show else [])
    dim.set_minor_locator(plt.NullLocator())
    if axis == "y" and show and ax.get_window_extent().height / ax.figure.dpi < 2.35:
        ax.get_yticklabels()[4].set_x(-14 / (ax.get_position().width * 504))
    if axis == "x":
        ax.tick_params(axis="x", rotation=65)


def point(ax, t, x, v, lo=None, hi=None, horizontal=False, size=None):
    y = np.clip(v, 0.1, 4)
    xy = (y, x) if horizontal else (x, y)
    if lo is not None:
        ends = np.clip([lo, hi], 0.1, 4)
        ax.plot(
            *((ends, [x, x]) if horizontal else ([x, x], ends)),
            color=key[t][1],
            lw=0.65,
        )
    opts = mark(t)
    if size:
        opts["ms"] = size
    ax.plot(*xy, **opts, clip_on=False, zorder=4)
    if v > 1.25:
        ax.plot(*xy, **mark("ring"), clip_on=False, zorder=5)


def save(f, n):
    f.canvas.draw()
    renderer = f.canvas.get_renderer()
    for txt in f.findobj(plt.Text):
        if not txt.get_visible() or not txt.get_text():
            continue
        b = txt.get_window_extent(renderer)
        if b.width and (
            b.x0 < -1
            or b.y0 < -1
            or b.x1 > f.bbox.width + 1
            or b.y1 > f.bbox.height + 1
        ):
            print("EDGE", txt.get_text())
    for ext in ("pdf", "png"):
        f.savefig(f"figures/S{n}.{ext}", dpi=300)
