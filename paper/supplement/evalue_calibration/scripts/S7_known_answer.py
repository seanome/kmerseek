import style as s
from data import auto_control, A, known, names, read
from panels import axis, curves, extra

f = s.page("S7   Random proteins against random databases", 9)
s.legend(
    f,
    [
        [
            s.label("base", "measured default"),
            s.label("model", "computed whole-score expectation"),
            s.noise,
            s.join,
        ],
        [
            *s.refs,
            "ring",
            s.label("auto", "automatic protein20 † (551 queries)"),
        ],
    ],
)
d = read("protein20/kmerseek_files_by_raw_score.tsv")
for i, a in enumerate(A):
    b = 0.785 - i * 0.127
    for j in range(4):
        ax = f.add_axes([0.092 + j * 0.229, b, 0.193, 0.094])
        q = known(a, j % 3)
        if i == 0:
            s.title(
                ax,
                [
                    "E. coli queries\nE. coli database",
                    "Yeast queries\nE. coli database",
                    "E. coli queries\nYeast database",
                    "By query length\nE ≤ 10, E. coli only",
                ][j],
            )
        if not j:
            f.text(
                0.027,
                b + 0.055,
                chr(97 + i) + "   " + names[a],
                fontfamily=s.mono,
                rotation=90,
                ha="center",
                va="center",
            )
        if q.empty:
            ax.set_axis_off()
            s.note(ax, 0.5, 0.5, "not measured")
            continue
        axis(ax, j == 3, j == 0)
        if j == 0:
            ax.set_yticks(
                [0.1, 0.25, 0.5, 1, 2, 4], labels=["0.1", "0.25", "0.5", "1", "2", "4"]
            )
            for k, t in enumerate(ax.get_yticklabels()):
                t.set_x(0)
        if j == 3:
            ax.set_xticks(range(4), labels=["<150", "150–\n299", "300–\n499", "500+"])
        if i < 2 and j == 3:
            ax.tick_params(labelbottom=False)
        for t in ax.get_xticklabels():
            t.set_linespacing(1.6)
        searches = {"base": q}
        if a == "protein20" and j in (0, 3):
            searches["auto"] = auto_control
        curves(ax, searches, j == 3)
f.text(0.41, 0.479, "E-value cutoff (expected chance regions)", ha="center")
f.text(0.878, 0.479, "Query length (residues)", ha="center")
f.text(0.645, 0.924, s.ratio)
for i, q in enumerate(["ecoli", "yeast"]):
    ax = f.add_axes([0.092 + i * 0.229, 0.363, 0.193, 0.098])
    rows = d[
        (d.kmerseek_output_file == f"known.protein20.{q}_iidq.ecoli_iid.parquet")
        & d.raw_score_at_least.isin([6, 7, 8])
    ]
    s.scale(ax, show=not i)
    if not i:
        ax.set_yticks(
            [0.1, 0.25, 0.5, 1, 2, 4], labels=["0.1", "0.25", "0.5", "1", "2", "4"]
        )
        for t in ax.get_yticklabels():
            t.set_x(0)
    ax.set_xticks([6, 7, 8])
    ax.set_xlim(5.6, 8.4)
    for r in rows.itertuples():
        print(q, r.raw_score_at_least, r.regions_over_exact_runs)
        s.point(ax, "model", r.raw_score_at_least - 0.1, 1)
        s.point(ax, "base", r.raw_score_at_least + 0.1, r.regions_over_exact_runs)
        ax.annotate(
            f"{r.regions_over_exact_runs:.2f}",
            (r.raw_score_at_least + 0.1, r.regions_over_exact_runs),
            xytext=(0, -16),
            textcoords="offset points",
            ha="center",
            arrowprops=dict(arrowstyle="-", lw=0.45),
        )
f.text(0.32, 0.325, "Minimum raw score S (score points)", ha="center")
f.text(0.57, 0.439, "d   protein20 by whole raw score", fontfamily=s.head, fontsize=9)
f.text(
    0.57,
    0.38,
    "Measured regions divided by the expected number\nof exact runs. Query compositions follow the two\ncolumns above. Both use the E. coli database.",
    linespacing=1.65,
)
extra(f, 0.311, control=True)
s.save(f, 7)
