import style as s
from data import log, new, read
from panels import extra, key, three

f = s.page("S3   Chance matches by query length at E ≤ 10", 9 if len(new) else 7.1)
key(f, False)
b = 0.687 if len(new) else 0.51
three(f, b, 1 - 1.24 / f.get_figheight() - b, True)
f.text(0.53, b - 0.35 / f.get_figheight(), "Query length (residues)", ha="center")
ax = f.add_axes([0.094, b - 0.262, 0.89, 0.16])
s.scale(ax)
ax.set_ylabel(s.ratio)
s.title(
    ax, "d   HP on whole proteins and pieces of proteins with at least 500 residues"
)

df = read("experiment-critic/cut_pieces_against_whole_proteins.csv").rename(
    columns={"found_pairs": "pairs_found", "expected_pairs": "pairs_expected"}
)
for c, offset in [(10, -0.1), (1, 0.1)]:
    q = df[df.cutoff == c]
    log(c, q)
    for i, r in enumerate(q.itertuples()):
        s.point(
            ax,
            "base",
            i + offset,
            r.found_over_expected,
            r.poisson95_low,
            r.poisson95_high,
        )
ax.set_xticks(
    range(8),
    [
        "Whole\n85–115",
        "Whole\n<150",
        "Whole\n150–299",
        "Whole\n300–499",
        "Uncut\n500+",
        "Pieces\n100",
        "Pieces\n200",
        "Pieces\n300",
    ],
)
for t in ax.get_xticklabels():
    t.set_linespacing(1.65)
ax.set_xlabel(
    "Query length (residues)      ·      Left mark E ≤ 10      ·      Right mark E ≤ 1"
)
extra(f, b - 0.332, True)
s.save(f, 3)
