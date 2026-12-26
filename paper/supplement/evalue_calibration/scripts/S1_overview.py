import style as s
from data import A, B, bounds, draws, fmt, names, new, runs, select, series, steps

f = s.page("S1   Shuffled yeast queries against the E. coli database", 9)
s.legend(
    f,
    [
        [
            s.label("base", "measured default"),
            "pairrule",
            "regionscaled",
            "mink1",
            "shuffledfit",
        ],
        ["kak093", "pairrule093", "regionscaled093"],
        [t for t in ["auto", "area", "filter"] if t in set(new.run)],
        [
            s.label("draw", "computed calibration draws"),
            s.label("model", "computed whole-score expectation"),
            s.noise,
        ],
        [*s.refs, "ring"],
    ],
)
cols = [
    ["base"],
    ["shuffledfit"],
    ["kak093"],
    ["pairrule", "pairrule093"],
    ["regionscaled", "regionscaled093"],
    ["mink1"],
    ["draw"],
    ["auto"],
    ["area"],
    ["filter"],
]
titles = [
    "Default",
    "Fit on shuffled sequences",
    "Closed form",
    "The rule pair",
    "The rule region-scaled",
    "One shared k-mer",
    "Calibration draws",
    "Automatic closed form †",
    "Search area by score length †",
    "Fit with the search’s k-mer filter †",
]


def strip(ax, a, col, show=False):
    if not any(t in runs(a) for t in col) and not (
        col == ["draw"] and len(draws(a, 10))
    ):
        ax.set_axis_off()
        s.note(ax, 0.5, 0.5, "not measured")
        return
    s.scale(ax, "x", False)
    ax.set_ylim(-0.65, 1.65)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_visible(False)
    data = runs(a)
    for y, c in [(1, 10), (0, 1)]:
        rows = [(t, series(data[t]).loc[c]) for t in col if t in data]
        if col == ["draw"]:
            rows = [("draw", r) for r in draws(a, c).itertuples()]
        if not rows:
            if y:
                s.note(ax, 0.63, 0.5, "not measured")
            continue
        for i, (t, r) in enumerate(rows):
            pos = y + ((len(rows) - 1) / 2 - i) * 0.31
            s.point(
                ax,
                t,
                pos,
                r.found_over_expected,
                *(bounds(r) if t != "draw" else ()),
                horizontal=True,
            )
            if r.found_over_expected < 0.1 and a in A:
                ax.annotate(
                    "←", (0.1, pos), xytext=(-9, -2), textcoords="offset points"
                )
            if t.endswith("093"):
                print("step", t, steps[t])
                s.point(ax, "model", pos - 0.32, steps[t], horizontal=True)
            print(a, t, c, fmt(r), r.pairs_found, r.pairs_expected, r.n_queries)
        ax.text(
            1.06,
            y,
            "  ".join(
                ("↓" if a in B and r.found_over_expected < 0.1 else "") + fmt(r)
                for t, r in rows
            ),
            va="center",
            transform=ax.get_yaxis_transform(),
        )


for j, col in enumerate(cols):
    bank = 0 if j < 4 else 1 if j < 7 else 2
    x = 0.158 + (j if bank == 0 else j - 4 if bank == 1 else j - 7) * (
        0.211 if not bank else 0.28
    )
    top = 0.843 - bank * 0.162
    f.text(x, top, titles[j], fontfamily=s.head, fontsize=7.3)
    for i, a in enumerate(A):
        b = top - 0.046 - i * 0.043
        ax = f.add_axes([x, b, 0.115, 0.042])
        strip(ax, a, col, i == 2)
        if j in [0, 4, 7]:
            f.text(0.018, b + 0.021, names[a], fontfamily=s.mono, va="center")
            if i == 0:
                for y, c in [(1, 10), (0, 1)]:
                    ax.text(
                        -0.07,
                        y,
                        f"E ≤ {c}",
                        ha="right",
                        va="center",
                        transform=ax.get_yaxis_transform(),
                    )
ax = f.add_axes([0.158, 0.36, 0.115, 0.012])
s.scale(ax, "x")
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.tick_params(axis="x", rotation=0)
for i, t in enumerate(ax.get_xticklabels()):
    if i in (1, 3, 5):
        t.set_y(-1.52)
        t.set_ha("right" if i == 3 else "left" if i == 5 else "center")
f.text(
    0.31,
    0.342,
    s.ratio
    + f"     ·     Top E ≤ 10, bottom E ≤ 1     ·     Open circles show {steps.kak093:.2f}.",
    va="center",
)
s.rule(f, 0.31)
f.text(
    0.02,
    0.29,
    "Additional alphabets   ·   Default calibration",
    fontfamily=s.head,
    fontsize=9,
)
for i, a in enumerate(B):
    x = 0.02 + i // 7 * 0.329
    b = 0.25 - i % 7 * 0.038
    name = a
    if len(a) > 17:
        split = a.rfind("_", 0, 17) + 1
        name = a[:split] + "\n" + a[split:]
    f.text(
        x,
        b + 0.019,
        name + (" †" if not select(a).empty else ""),
        va="center",
        fontfamily=s.mono,
    )
    ax = f.add_axes([x + 0.154, b, 0.084, 0.037])
    strip(ax, a, ["base"], False)

s.save(f, 1)
