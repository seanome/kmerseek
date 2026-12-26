import style as s
from data import read

d = read("protein20/protein20_pairs_by_raw_score_with_lines.csv")
f = s.page("S6   protein20 pairs by whole raw score", 4.2)
s.legend(
    f,
    [
        [
            s.label("base", "measured pairs"),
            (s.line(s.grey, "--", marker="o", mfc="none"), "computed closed form"),
            s.fit,
            s.dots,
        ]
    ],
)
for i, (q, db) in enumerate(
    [("yeast", "ecoli"), ("ecoli", "yeast"), ("ecoli", "ecoli")]
):
    r = d[d.stem == f"base.protein20.{q}_shuffled.{db}"].sort_values(
        "raw_score_at_least"
    )
    ax = f.add_axes([0.085 + i * 0.307, 0.16, 0.282, 0.55])
    ax.set_yscale("log")
    ax.set_ylim(0.001, 1e7)
    ax.set_xlim(4.5, 12.5)
    if not i:
        ax.set_ylabel("Pairs (count)")
    else:
        ax.set_yticklabels([])
    nice = lambda x: "E. coli" if x == "ecoli" else x
    s.title(
        ax,
        chr(97 + i)
        + "   Shuffled "
        + nice(q)
        + " queries\n     "
        + nice(db)
        + " database",
    )
    ax.axvspan(4.5, 6.5, hatch="....", ec=s.pale, fc="none", lw=0)
    x = r.raw_score_at_least
    y = r.pairs_found_measured
    z = r.closed_form_pairs_in_source_table_computed
    ax.set_xticks(x)
    ax.plot(x, r.fitted_line_pairs_computed, color=s.indigo, lw=1)
    ax.plot(x, z, c=s.grey, ls="--", lw=0.8)
    ax.plot(x, z, **s.mark("model"))
    ax.plot(x[y > 0], y[y > 0], **s.mark("base"))
    print(r.stem.iloc[0], list(zip(x, y, z, r.fitted_line_pairs_computed, y / z)))
f.text(0.53, 0.04, "Minimum raw score S (score points)", ha="center")
s.save(f, 6)
