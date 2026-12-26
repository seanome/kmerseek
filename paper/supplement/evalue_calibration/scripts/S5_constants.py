import style as s
import numpy as np
from data import names, read

d = read("xC/calibrations.csv")
d = d[d.state == "done"].copy()
d["name"] = d.name.str.strip("`")
constants = read("fitted_constants_per_index.csv")
extra = read("part_b_fitted_constants.csv")
extra = extra[(extra.index_name == "default") & (extra.database == "E. coli")]
f = s.page(
    "S5   How the fitted constants vary with the calibration proteins",
    min(9, 5.7 + len(extra) * 0.19),
)
s.legend(
    f,
    [
        [
            s.label("base", "measured default fit"),
            s.label("shuffledfit", "measured fit on shuffled sequences"),
            s.label("model", "computed closed-form K"),
            s.formula,
        ]
    ],
)
f.text(
    0.025,
    1 - 0.83 / f.get_figheight(),
    "Numbers beside points give the seed used to choose 200 calibration proteins.",
)
for i in range(2):
    ax = f.add_axes(
        [0.247 + i * 0.376, 0.088, 0.337, 1 - 0.088 - 1.2 / f.get_figheight()]
    )
    s.title(ax, ["a   Scale", "b   Slope"][i])
    if i:
        ax.set_xlim(0.3, 1.1)
        ax.axvline(1, c=s.grey, ls="--", lw=0.8)
    else:
        ax.set_xscale("log")
        ax.set_xlim(0.00005, 2)
        vals = [0.0001, 0.001, 0.01, 0.1, 1]
        ax.set_xticks(vals, labels=list(map(str, vals)))
        ax.xaxis.set_minor_locator(s.plt.NullLocator())
    ax.set_xlabel(["K (no unit)", r"$r_{database}$ (no unit)"][i])
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    yt = []
    yl = []
    p = 0
    for (name, db), g in d.groupby(["setting", "database"], sort=False):
        a = next(k for k in names if names[k] == name)
        K = constants[
            (constants.alphabet == a)
            & (constants.database == db)
            & (constants.index_name == "default")
        ].closed_form_K_computed.item()
        print(name, db, K)
        yt.append(p + len(g) / 2)
        yl.append(name + " on " + db)
        if not i:
            ax.plot(K, p + len(g) / 2, **s.mark("model"))
        for r in g.itertuples():
            t = "base" if r.name.startswith("seed") else "shuffledfit"
            print(r.name, r.K, r.r_database)
            below = not i and r.K.startswith("below")
            x = r.r_database if i else 0.00005 if below else float(r.K)
            ax.plot(x, p, **s.mark(t), clip_on=False)
            left = i and x > 0.90
            ax.annotate(
                ("← " + r.K + "   " if below else "") + r.name[-1],
                (x, p),
                xytext=(-10 if left else 10, 0),
                va="center",
                ha="right" if left else "left",
                textcoords="offset points",
                arrowprops=dict(arrowstyle="-", lw=0.45, color=s.key[t][1]),
            )
            p += 1
        p += 1
    if len(extra):
        ax.axhline(p - 0.8, lw=0.6, color=s.pale)
    for r in extra.itertuples():
        yt.append(p)
        yl.append(r.alphabet + " †")
        v = float(r.r_database if i else r.K)
        x = np.clip(v, *ax.get_xlim())
        ax.plot(x, p, **s.mark("base"), clip_on=False)
        left = x > 0.90
        text = "1" if x == v else (f"1  {v:g} →" if left else f"← {v:g}   1")
        ax.annotate(
            text,
            (x, p),
            xytext=(-10 if left else 10, 0),
            va="center",
            ha="right" if left else "left",
            textcoords="offset points",
            arrowprops=dict(arrowstyle="-", lw=0.45),
        )
        print(r.alphabet, r.K, r.r_database)
        p += 1.25
    ax.set_ylim(p - 0.6, -0.7)
    ax.set_yticks(yt, labels=yl if not i else [""] * len(yt), fontfamily=s.mono)
s.save(f, 5)
