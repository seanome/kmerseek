import style as s
import numpy as np
from data import A, bounds, read, select, series

rules = ["base", "pairrule", "regionscaled"]
mem = read("p3b/membrane_pairs_real_and_reversed.tsv")


def fetch(a, i, j, c):
    t = rules[j]
    if i < 3:
        if i == 1 and j == 2:
            return
        run = [t, ["iidreal", "iidrealpair", None][j], "reversed" if j == 0 else t][i]
        q = select(a, run, ["shuffled", "random", "reversed real"][i])
        r = series(q).loc[c]
        return (
            r.found_over_expected,
            *bounds(r),
            r.pairs_found,
            r.pairs_expected,
            r.n_queries,
        )
    file = ["real", "realpair", "realscaled"][j]
    df = read(
        "homolog-labels/" + file + ".hp_lehninger2.yeast.sub8.ecoli.by_cutoff.tsv"
    )
    r = df[df.evalue_cutoff == c].squeeze()
    if i == 3:
        v, n, e = (
            r.found_over_expected_not_loose,
            r.found_not_loose,
            r.expected_not_loose,
        )
    else:
        m = mem[
            (mem.queries == "real, no shared annotation")
            & (mem.rule == ["default rule", "rule pair", "rule region-scaled"][j])
            & (mem.evalue_cutoff == c)
        ].squeeze()
        if i == 4:
            return (
                m.both_membrane_found_over_expected,
                m.both_membrane_low95,
                m.both_membrane_high95,
                m.both_membrane_found,
                m.both_membrane_expected,
                r.n_queries,
            )
        v, n, e = m.other_found_over_expected, m.other_found, m.other_expected
    return v, *((n + np.array([-1, 1]) * 1.96 * np.sqrt(n)) / e), n, e, r.n_queries


rows = [
    "Shuffled yeast",
    "Random, yeast composition",
    "Reversed real yeast",
    "Real, no shared annotation",
    "     Both proteins in membranes",
    "     All other pairs",
]
if __name__ == "__main__":
    f = s.page(
        "S4   Membrane protein pairs exceed the limit under both alternative rules", 7.3
    )
    s.legend(
        f,
        [
            [s.label("base", "measured default"), "pairrule", "regionscaled", s.noise],
            [*s.refs, "ring"],
        ],
    )
    for idx, (a, inds, b, h) in enumerate(
        [(A[0], range(6), 0.357, 0.475), (A[1], [0, 2], 0.105, 0.16)]
    ):
        ax = f.add_axes([0.314, b, 0.58, h])
        s.scale(ax, "x")
        ax.set_ylim(len(inds) - 0.5, -0.5)
        ax.spines["left"].set_visible(False)
        ax.set_yticks([])
        s.title(
            ax,
            (
                "a   HP"
                if idx == 0
                else "b   gbmr4   ·   Other query groups were not measured"
            ),
        )
        for y, i in enumerate(inds):
            ax.text(
                -0.12,
                y,
                rows[i],
                ha="right",
                va="center",
                transform=ax.get_yaxis_transform(),
            )
            for k, c in enumerate([10, 1]):
                yy = y + (-0.2 if k == 0 else 0.2)
                if y == 0:
                    ax.text(
                        -0.015,
                        yy,
                        f"E ≤ {c}",
                        ha="right",
                        va="center",
                        transform=ax.get_yaxis_transform(),
                    )
                for j, t in enumerate(rules):
                    result = fetch(a, i, j, c)
                    if result is None:
                        s.note(ax, 0.26, yy, "region-scaled not measured")
                        continue
                    v, lo, hi, n, e, _ = result
                    print(a, rows[i], t, c, f"{v:.2f}", n, e)
                    pos = yy + (j - 1) * 0.105
                    s.point(ax, t, pos, v, lo, hi, True)
                    if v > 4:
                        ax.annotate(
                            f"→  {v:.2f}",
                            (4, pos),
                            xytext=(6, -2),
                            textcoords="offset points",
                        )
        if idx:
            ax.set_xlabel(s.ratio)
    s.save(f, 4)
