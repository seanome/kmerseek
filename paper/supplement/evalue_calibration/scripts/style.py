"""Colours, fonts and marks of figures S1 to S7. No other file names a colour, font or marker.

Shape says which rule for the chance match rate. Colour says where K and r_database come from.
Filled means measured; open or dashed means computed.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib import font_manager

FONT_FOLDER = Path(__file__).resolve().parent.parent / "fonts"
WIDTH = 7.0  # inches, the widest a figure may be
MAX_HEIGHT = 9.0
SIZE = 7  # points, the smallest type
PANEL_SIZE = 8.5
TITLE_SIZE = 10

BLACK, TEAL, GREY = "#111111", "#12766A", "#6B6B6B"
PALE, RED, INDIGO = "#BBBBBB", "#B2182B", "#5247B5"
SKY, BROWN, WHITE = "#3B8FC2", "#8C5A2B", "#FFFFFF"

MARK_SIZE = 4.2
THIN = 0.7
JOIN = 0.5
AXIS_LINE = 0.5
RING_SIZE = 8.5
BAND_ALPHA = 0.3
DOTS = "...."


def _filled(marker, colour, edge=None):
    return dict(marker=marker, mfc=colour, mec=edge or colour, mew=0.9 if edge else 0.3,
                ms=MARK_SIZE, ls="none", color=colour)


# name: (how it is drawn, what it means)
MARKS = {
    "default": (_filled("o", BLACK), "measured: default rule, default fit"),
    "pair": (_filled("s", BLACK), "measured: the rule `pair`, default fit"),
    "scaled": (_filled("^", BLACK) | {"ms": 4.8},
               "measured: the rule `region-scaled`, default fit"),
    "shuffled fit": (_filled("o", TEAL),
                     "measured: default rule, fit on shuffled sequences"),
    "closed": (_filled("o", GREY), "measured: default rule, closed form"),
    "closed pair": (_filled("s", GREY), "measured: the rule `pair`, closed form"),
    "closed scaled": (_filled("^", GREY) | {"ms": 4.8},
                      "measured: the rule `region-scaled`, closed form"),
    "one k-mer": (_filled("P", BLACK) | {"ms": 5},
                  "measured: default rule and fit, one shared k-mer"),
    "auto": (_filled("o", GREY, BLACK), "measured: automatic closed form"),
    "area": (_filled("o", SKY), "measured: search area by score length"),
    "filter": (_filled("o", BROWN), "measured: fit with the search's k-mer filter"),
    "draw": (dict(marker="|", mec=BLACK, mew=0.9, ms=6, ls="none", color=BLACK),
             "computed: default search scored with another calibration draw (seed 2, 3 or 4)"),
    "formula": (dict(marker="o", mfc="none", mec=GREY, mew=0.9, ms=6.6, ls="none",
                     color=GREY),
                "computed: what right E-values would read"),
}
LINES = {
    "range": (dict(color=BLACK, lw=THIN), "computed: approximate 95% range"),
    "one": (dict(color=PALE, lw=0.8), "found over expected = 1"),
    "limit": (dict(color=RED, lw=THIN, ls=(0, (4, 2))), "the limit 1.25"),
    "closed line": (dict(color=GREY, lw=0.9, ls=(0, (4, 2))),
                    "computed: closed form"),
    "fitted line": (dict(color=INDIGO, lw=1.1), "computed: line of the default fit"),
}
RING = (dict(marker="o", mfc="none", mec=RED, mew=0.9, ms=RING_SIZE, ls="none"),
        "this value is above 1.25")
BAND = (dict(color=PALE, alpha=BAND_ALPHA, lw=0), "found over expected 0.8 to 1.25")
DOTTED = (dict(fc="none", ec=PALE, hatch=DOTS, lw=0), "count incomplete here")
DAGGER = "†"
NOT_MEASURED = "not measured"

HEADING = font_manager.FontProperties(fname=FONT_FOLDER / "Fraunces-SemiBold.ttf")
MONO = font_manager.FontProperties(
    fname=FONT_FOLDER / "FantasqueSansMono-Regular.ttf", size=SIZE)


def heading(size=PANEL_SIZE):
    font = HEADING.copy()
    font.set_size(size)
    return font


def use():
    """Set fonts and line widths. The fonts are read from fonts/, not from the computer."""
    manager = font_manager.fontManager
    files = ["SourceSans3-Regular.ttf", "SourceSans3-It.ttf", "FantasqueSansMono-Regular.ttf"]
    ours = ("Source Sans 3", "Fantasque Sans Mono")
    manager.ttflist = [f for f in manager.ttflist if f.name not in ours]
    for name in files:
        manager.addfont(FONT_FOLDER / name)
    matplotlib.rcParams.update({
        "font.family": "Source Sans 3",
        "font.size": SIZE,
        "mathtext.fontset": "custom",
        "mathtext.rm": "Source Sans 3",
        "mathtext.it": "Source Sans 3:italic",
        "mathtext.tt": "Fantasque Sans Mono",
        "pdf.fonttype": 42,
        "axes.linewidth": AXIS_LINE,
        "axes.edgecolor": BLACK,
        "axes.labelcolor": BLACK,
        "axes.labelsize": SIZE,
        "axes.labelpad": 2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "text.color": BLACK,
        "xtick.labelsize": SIZE,
        "ytick.labelsize": SIZE,
        "xtick.major.width": AXIS_LINE,
        "ytick.major.width": AXIS_LINE,
        "xtick.major.size": 2,
        "ytick.major.size": 2,
        "xtick.major.pad": 1.5,
        "ytick.major.pad": 1.5,
        "hatch.linewidth": 0.4,
        "savefig.dpi": 300,
        "figure.facecolor": WHITE,
    })
