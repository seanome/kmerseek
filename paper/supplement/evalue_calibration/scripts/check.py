"""Compare source selections to the supplied figure checks. Never used for drawing."""

from S4_controls import fetch
from data import A, known, names, read, select, series, steps

checks = []


def check(n, what, values, expected):
    exp = expected.split()
    assert len(exp) == len(values)
    for i, (value, e) in enumerate(zip(values, exp)):
        digits = len(e.split(".")[1]) if "." in e else 0
        got = f"{value:.{digits}f}"
        checks.append(
            [
                f"S{n}",
                what + (f" ({i+1})" if len(values) > 1 else ""),
                e,
                got,
                "yes" if got == e else "no",
            ]
        )


hp, gb, pr = A


def row(a, t="base", c=10):
    return series(select(a, t)).loc[c]


for a, t, v in [
    (hp, "base", "0.69 0.66"),
    (hp, "shuffledfit", "0.80"),
    (hp, "pairrule", "0.98"),
    (hp, "regionscaled", "0.84"),
    (hp, "mink1", "0.72"),
    (gb, "base", "0.72"),
    (pr, "base", "0.81 0.15"),
    (pr, "kak093", "0.23 0.25"),
]:
    check(
        1,
        (
            names[a] + " " + t + " at 10 then 1"
            if " " in v
            else names[a] + " " + t + " at 10"
        ),
        [row(a, t, c).found_over_expected for c in [10, 1][: len(v.split())]],
        v,
    )
check(
    1,
    "HP default found, expected",
    [row(hp).pairs_found, row(hp).pairs_expected],
    "5236 7590",
)
check(1, "HP one shared k-mer found", [row(hp, "mink1").pairs_found], "5438")
check(1, "protein20 expected ratio", [steps.kak093], "0.34")
for a, t, v in [
    (gb, "base", "0.91 0.72 0.54 0.66"),
    (gb, "pairrule", "0.82 0.86 0.94 1.26"),
    (hp, "base", "0.74 0.69 0.66 0.57"),
]:
    check(
        2,
        names[a] + " " + t + " at 100, 10, 1, 0.1",
        series(select(a, t)).found_over_expected,
        v,
    )
check(
    2,
    "gbmr4 at 0.1, default then pair counts",
    [row(gb, t, 0.1).pairs_found for t in ["base", "pairrule"]],
    "25 24",
)
for t, v in [("base", "0.43 0.66 0.76 0.76"), ("pairrule", "0.50 0.84 0.99 1.23")]:
    check(
        3,
        "HP " + t + " shortest to longest",
        series(select(hp, t), True).found_over_expected,
        v,
    )
pieces = read("experiment-critic/cut_pieces_against_whole_proteins.csv")
for i, v in [(5, "0.58 0.52"), (4, "1.09 1.03")]:
    check(
        3,
        ["uncut", "100 residues"][i - 4] + " at 10 then 1",
        pieces.iloc[2 * i : 2 * i + 2].found_over_expected,
        v,
    )
for i, c, v in [
    (2, 10, "0.77 1.40 1.00"),
    (3, 10, "0.77 1.39 0.99"),
    (4, 10, "1.06 4.49 1.90"),
    (4, 1, "1.19 6.27 2.38"),
    (5, 10, "0.75 1.21 0.93"),
]:
    check(
        4,
        ["reversed", "no shared annotation", "membrane", "other"][i - 2]
        + f" at {c}, default, pair, region-scaled",
        [fetch(hp, i, j, c)[0] for j in range(3)],
        v,
    )
check(4, "HP reversed pair found, expected", fetch(hp, 2, 1, 10)[3:5], "10646 7590")
check(4, "gbmr4 reversed pair", [fetch(gb, 2, 1, 10)[0]], "1.42")
d = read("xC/calibrations.csv")
f = read("fitted_constants_per_index.csv")
for a, ks, rs, k in [
    (hp, "0.0131 0.0171 0.0066", "0.946 0.966 0.896", "0.1517"),
    (pr, None, "0.550 0.835 0.404", "0.9282"),
]:
    q = d[
        (d.setting == names[a])
        & (d.database == "E. coli")
        & d.name.str.strip("`").isin(["seed1", "seed3", "seed4"])
    ]
    if ks:
        check(5, "HP K seeds 1, 3, 4", q.K.astype(float), ks)
    check(5, names[a] + " slope seeds 1, 3, 4", q.r_database, rs)
    check(
        5,
        names[a] + " closed K",
        f[
            (f.index_name == "default") & (f.database == "E. coli") & (f.alphabet == a)
        ].closed_form_K_computed,
        k,
    )
df = read("protein20/protein20_pairs_by_raw_score_with_lines.csv")
for k, v in [(7, "8974 12179 15296 0.74"), (9, "36 45.9 712")]:
    r = df[
        (df.stem == select(pr).stem.iloc[0]) & (df.raw_score_at_least == k)
    ].squeeze()
    n, e = r.pairs_found_measured, r.closed_form_pairs_in_source_table_computed
    check(
        6,
        f"S ≥ {k}, found, formula, fit, ratio",
        [n, e, r.fitted_line_pairs_computed, n / e][: len(v.split())],
        v,
    )
for a, v in zip(
    A, ["0.86 0.83 0.73 0.58", "1.00 0.97 0.86 0.62", "0.31 1.04 0.39 0.10"]
):
    check(
        7, names[a] + " at 100, 10, 1, 0.1", series(known(a, 0)).found_over_expected, v
    )
r = series(known(hp, 0)).loc[10]
check(7, "HP found, expected", [r.pairs_found, r.pairs_expected], "4592 5510")
check(
    7,
    "HP shortest to longest",
    series(known(hp, 0), True).found_over_expected,
    "0.51 0.86 0.96 1.09",
)
d = read("protein20/kmerseek_files_by_raw_score.tsv")
check(
    7,
    "protein20 whole scores 6, 7, 8",
    d[
        (d.kmerseek_output_file == "known.protein20.ecoli_iidq.ecoli_iid.parquet")
        & d.raw_score_at_least.isin([6, 7, 8])
    ].regions_over_exact_runs,
    "0.98 0.98 0.96",
)
print("| Figure | What | Expected | Observed | Same |\n|---|---|---:|---:|---|")
for r in checks:
    print("| " + " | ".join(r) + " |")
assert all(r[-1] == "yes" for r in checks)
