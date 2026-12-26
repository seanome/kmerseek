"""Colours, fonts and marks of figures S1 to S7. No other file names a colour, font or marker.

Shape says which rule for the chance match rate. Colour says where K and r_database come from.
Filled means measured; open or dashed means computed.
"""

import matplotlib

matplotlib.use("Agg")
from matplotlib import font_manager



def _installed(*names):
    """The first of these fonts that is on the computer; an error when none is."""
    have = {f.name for f in font_manager.fontManager.ttflist}
    for name in names:
        if name in have:
            return name
    raise RuntimeError("none of these fonts is installed: " + ", ".join(names))


# The Liberation fonts have the same letter widths as Arial and Courier New (Linux).
SANS = _installed("Arial", "Liberation Sans")
CODE = _installed("Courier New", "Liberation Mono")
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

HEADING = font_manager.FontProperties(family=SANS, weight="bold")
MONO = font_manager.FontProperties(family=CODE, size=SIZE)


def heading(size=PANEL_SIZE):
    font = HEADING.copy()
    font.set_size(size)
    return font


def use():
    """Set fonts and line widths."""
    matplotlib.rcParams.update({
        "font.family": SANS,
        "font.size": SIZE,
        "mathtext.fontset": "custom",
        "mathtext.rm": SANS,
        "mathtext.it": f"{SANS}:italic",
        "mathtext.tt": CODE,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",  # text stays text, for editing
        "svg.hashsalt": "S",  # the same file at every run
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
