"""Common axes for the cutoff and query-length comparisons."""

import style as s
import numpy as np
from data import (
    A,
    B,
    bounds,
    cuts,
    draws,
    fmt,
    known,
    labels,
    log,
    names,
    new,
    runs,
    select,
    series,
    steps,
)


def key(f, second=True):
    rows = [
        [
            s.label("base", "measured default"),
            "pairrule",
            "regionscaled",
            "mink1",
            "shuffledfit",
        ],
        ["kak093", "pairrule093", "regionscaled093"],
    ]
    if second:
        rows.append([t for t in ["auto", "area", "filter"] if t in set(new.run)])
        rows.append(
            [
                s.label("draw", "computed calibration draws"),
                s.label("model", "computed whole-score expectation"),
            ]
        )
    rows.append([*s.refs, "ring", s.noise, s.join])
    s.legend(f, rows)


def axis(ax, length=False, show=True):
    s.scale(ax, show=show)
    if length:
        ax.set(xlim=(-0.55, 3.55), xticks=range(4), xticklabels=labels)
    else:
        ax.set_xscale("log")
        ax.set_xlim(275, 0.035)
        ax.set_xticks(cuts, labels=["100", "10", "1", "0.1"])
        ax.xaxis.set_minor_locator(s.plt.NullLocator())


def curves(ax, allruns, length=False, a=None):
    more = not length and a in A
    below = []
    count = len(allruns) + (3 if more else 0)
    spread = 0.10 if count == 2 else 0.32
    offsets = np.linspace(-spread, spread, count) if count > 1 else [0]

    def xval(i, j):
        return j + offsets[i] if length else cuts[j] * 10 ** (-offsets[i])

    for i, (t, q) in enumerate(allruns.items()):
        rows = series(q, length)
        log(q.stem.iloc[0], rows)
        x = [xval(i, j) for j in range(4)]
        ax.plot(x, rows.found_over_expected.clip(0.1, 4), lw=0.5, color=s.key[t][1])
        for j, (_, r) in enumerate(rows.iterrows()):
            v = r.found_over_expected
            s.point(ax, t, x[j], v, *bounds(r), size=3.1 if more else None)
            if v < 0.1 or v > 4 or r.pairs_found < 10:
                if more and v < 0.1:
                    below.append((x[j], t, r))
                    continue
                off = -17 if v > 4 else 12
                ax.annotate(
                    ("↑ " if v > 4 else "↓ " if v < 0.1 else "") + fmt(r),
                    (x[j], np.clip(v, 0.1, 4)),
                    xytext=(0, off),
                    textcoords="offset points",
                    ha="center",
                    arrowprops=dict(arrowstyle="-", lw=0.45),
                    annotation_clip=False,
                )
    if more:
        for j, c in enumerate(cuts[1:], 1):
            for k, (_, r) in enumerate(draws(a, c).iterrows()):
                x = xval(len(allruns) + k, j)
                v = r.found_over_expected
                s.point(ax, "draw", x, v)
                if v < 0.1:
                    below.append((x, "draw", r))
        for i, (x, t, r) in enumerate(sorted(below, key=lambda item: -item[0])):
            xpos = (i + 0.5) / len(below)
            hinge = (xpos, -0.151)
            ax.annotate(
                "",
                (x, 0.1),
                xytext=hinge,
                textcoords="axes fraction",
                arrowprops=dict(arrowstyle="-", lw=0.4, color=s.key[t][1], shrinkA=0),
            )
            ax.annotate(
                "↓ " + fmt(r),
                hinge,
                xycoords="axes fraction",
                xytext=(xpos, -0.217 if i % 2 else -0.297),
                textcoords="axes fraction",
                ha="center",
                color=s.key[t][1],
                arrowprops=dict(arrowstyle="-", lw=0.4, color=s.key[t][1], shrinkB=0),
            )
        if "kak093" in allruns:
            ax.plot(cuts, [steps.kak093] * 4, ls="--", color=s.grey, lw=0.6)
            for c in cuts:
                s.point(ax, "model", c, steps.kak093)


def three(f, bottom, h, length):
    for i, a in enumerate(A):
        ax = f.add_axes([0.094 + i * 0.306, bottom, 0.276, h])
        axis(ax, length, i == 0)
        if i == 0:
            ax.set_ylabel(s.ratio)
        s.title(ax, chr(97 + i) + "   " + names[a])
        if not length:
            ax.xaxis.tick_top()
            ax.set_title(ax.get_title(loc="left"), loc="left", pad=5)
        d = runs(a)
        if length:
            for t in ["auto", "area", "filter"]:
                d.pop(t, None)
        curves(ax, d, length, a)


def extra(f, top, length=False, control=False):
    have = [a for a in B if not (known(a, 0) if control else select(a)).empty]
    if not have:
        return
    s.rule(f, top)
    intro = (
        "Random E. coli   ·   Left, E-value cutoff (expected chance regions)     Right, length groups 1–4 as above at E ≤ 10"
        if control
        else (
            "e   Shuffled yeast   ·   Query length (residues) at E ≤ 10"
            if length
            else "Shuffled yeast   ·   E-value cutoff (expected chance regions)"
        )
    )
    f.text(0.02, top - 0.02, intro, fontsize=8, fontfamily=s.head)
    top -= 0.054
    n = min(4, len(have))
    rows = int(np.ceil(len(have) / n))
    h = (top - 0.035) / rows
    for i, a in enumerate(have):
        y = top - (i // n + 1) * h + 0.035 - (0.018 if control and i >= 12 else 0)
        wide = control and i >= 12
        ax = f.add_axes(
            [
                0.07 + i % n * 0.92 / n * (2 if wide else 1),
                y,
                0.845 / n * (2 if wide else 1),
                h - 0.025,
            ]
        )
        s.scale(ax, show=False)
        if i % n == 0:
            tick = (
                s.ticks
                if h > 0.20
                else [0.1, 0.5, 1, 2, 4] if h > 0.12 else [0.1, 1, 4]
            )
            ax.set_yticks(tick, labels=list(map(str, tick)))
        ax.set_title(a + " †", fontfamily=s.mono, fontsize=7, pad=3)
        q = known(a, 0) if control else select(a)
        xs = [0, 1, 2, 3]
        if control:
            xs.extend([4.8, 5.8, 6.8, 7.8])
        ax.set_xlim(-0.5, xs[-1] + 0.5)
        ax.set_xticks(
            xs,
            labels=(["100", "10", "1", "0.1"] if not length else labels)
            + (["1", "2", "3", "4"] if control else []),
        )
        if not (control and i // n == rows - 2) and i + n < len(have):
            ax.tick_params(labelbottom=False)
        if control and i % n == 0:
            ax.get_yticklabels()[1].set_x(-0.1)
        for by_length in ([False, True] if control else [length]):
            data = series(q, by_length)
            log(a, data)
            x = xs[-4:] if by_length else xs[:4]
            ax.plot(x, data.found_over_expected.clip(0.1, 4), lw=0.55, color=s.black)
            for pos, r in zip(x, data.itertuples()):
                v = r.found_over_expected
                s.point(ax, "base", pos, v, *bounds(r), size=3)
                if v < 0.1 or v > 4 or r.pairs_found < 10:
                    if (data.found_over_expected < 0.1).all():
                        if pos == x[1]:
                            nums = "  ".join(fmt(z) for z in data.itertuples())
                            if not control and not (data.pairs_found == 0).all():
                                nums = (
                                    fmt(next(data.itertuples())) + " then 0.00 (0) × 3"
                                )
                            if (data.pairs_found == 0).all():
                                nums = "0.00 (0) at all four"
                            ax.text(np.mean(x), 0.23, "↓ " + nums, ha="center")
                        continue
                    ax.annotate(
                        ("↓" if v < 0.1 else "↑" if v > 4 else "") + fmt(r),
                        (pos, np.clip(v, 0.1, 4)),
                        xytext=(0, 9 if v < 1 else -12),
                        ha="center",
                        textcoords="offset points",
                        arrowprops=dict(arrowstyle="-", lw=0.45),
                    )
