"""Draw the per-alphabet comparison as an editable SVG with labeled counts."""

import csv
from pathlib import Path
from html import escape

rows = list(csv.DictReader(Path("tables/stop_results.csv").open()))
alpha = list(csv.DictReader(Path("tables/alphabets.csv").open()))
ink = "#19334a"
colors = ["#9f490d", "#006e76"]
parts = [
    '<svg xmlns="http://www.w3.org/2000/svg" width="760" height="806" viewBox="0 0 760 806">',
    '<rect width="760" height="806" fill="white"/>',
]


def label(x, y, value, size=14, bold=False, anchor="start", color=ink):
    weight = 700 if bold else 400
    parts.append(
        f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="Arial, sans-serif" font-size="{size}" font-weight="{weight}" fill="{color}">{escape(str(value))}</text>'
    )


def rect(x, y, w, h, color):
    parts.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{color}"/>')


label(20, 32, "How often does the fit stop early on random proteins?", 21, True)
label(
    20,
    57,
    "Bars count false stops. Each row tests 30 random databases except cys2, tested once.",
)
label(
    20,
    80,
    "A fit needs at least 9 usable score bins to test a stop. A dash means no test was possible.",
)
label(20, 114, "Alphabet", 14, True)
label(248, 114, "Fitted", 14, True, "middle")
label(315, 114, "Testable", 14, True, "middle")
for x, title, color in zip([369, 565], ["Current rule", "Eight-bin safeguard"], colors):
    rect(x, 103, 11, 11, color)
    label(x + 17, 114, title, 14, True)
totals = [0] * 4


def order(a):
    group = [r for r in rows if r["alphabet"] == a["alphabet"] and int(r["draw"]) > 0]
    return (
        -sum(int(r["current_lost"] or 0) > 0 for r in group),
        -sum(int(r["usable"] or 0) > 8 for r in group),
        -sum(bool(r["usable"]) for r in group),
        a["alphabet"],
    )


for i, a in enumerate(sorted(alpha, key=order)):
    y = 142 + 26 * i
    if i % 2 == 0:
        rect(10, y - 18, 740, 26, "#eef4f6")
    group = [r for r in rows if r["alphabet"] == a["alphabet"] and int(r["draw"]) > 0]
    assert len(group) == (1 if a["alphabet"] == "cys2" else 30)
    tests = [r for r in group if int(r["usable"] or 0) > 8]
    counts = [
        sum(bool(r["usable"]) for r in group),
        len(tests),
        *[sum(int(r[m + "_lost"]) > 0 for r in tests) for m in ("current", "targeted")],
    ]
    totals = [u + v for u, v in zip(totals, counts)]
    label(20, y, a["alphabet"])
    for x, v in zip([248, 315], counts):
        label(x, y, v, 14, False, "middle")
    for x, v, color in zip([369, 565], counts[2:], colors):
        if tests:
            rect(x, y - 10, 10 * v, 10, color)
        label(x + 10 * v + 6, y, v if tests else "–")
label(20, 778, "Total", 15, True)
for x, v in zip([248, 315, 394, 596], totals):
    label(x, 778, v, 15, True, "middle")
Path("figures/stopping.svg").write_text("\n".join(parts + ["</svg>", ""]))
