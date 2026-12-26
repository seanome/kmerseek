"""Select December searches separately from later measurements."""

import pandas as pd
import numpy as np


def read(name):
    return pd.read_csv(
        "tables/" + name, sep="\t" if name.endswith(".tsv") else ",", comment="#"
    )


main = read("found_over_expected_all_runs.csv")
assert len(main) == 1304 and main.stem.nunique() == 67
new = read("part_b_found_over_expected.csv")
auto_control = new[new.stem == "auto.protein20.known"]
alph = read("alphabets.csv")
A = ["hp_lehninger2", "gbmr4", "protein20"]
B = [a for a in alph.alphabet if a not in A]
names = dict(zip(A, ["HP", "gbmr4", "protein20"]))
cuts = [100, 10, 1, 0.1]
groups = ["under 150", "150-299", "300-499", "500+"]
labels = ["<150", "150–299", "300–499", "500+"]
trials = [
    "base",
    "shuffledfit",
    "kak093",
    "pairrule",
    "pairrule093",
    "regionscaled",
    "regionscaled093",
    "mink1",
    "auto",
    "area",
    "filter",
]
overview = read("comparisons/overview_by_setting_query_kind_rule_fit.csv")
steps = (
    overview[
        overview.query_kind.str.startswith("shuffled, other species")
        & (overview.queries_to_targets == "yeast → E. coli")
    ]
    .set_index("run")
    .model_step_factor
)
refits = read("experiment-critic/found_over_expected_under_other_draws.csv").rename(
    columns={
        "found_pairs": "pairs_found",
        "expected_pairs": "pairs_expected",
        "queries": "n_queries",
    }
)


def select(a, t="base", kind="shuffled", species="yeast", db="E. coli"):
    df = new if a in B or t in ("auto", "area", "filter") else main
    q = df[
        (df.alphabet == a)
        & (df.run == t)
        & (df.query_kind == kind)
        & (df.query_species == species)
        & (df.database == db)
    ]
    assert q.empty or q.stem.nunique() == 1
    return q


def series(df, length=False):
    if length:
        return df[df.cutoff == 10].set_index("query_length_group").loc[groups]
    return df[df.query_length_group == "all"].set_index("cutoff").loc[cuts]


def runs(a):
    return {t: select(a, t) for t in trials if not select(a, t).empty}


def draws(a, c):
    return refits[
        (refits.search == select(a).stem.iloc[0])
        & refits.refit.isin(["seed2", "seed3", "seed4"])
        & (refits.cutoff == c)
    ]


def bounds(r):
    return (
        r.pairs_found + np.array([-1, 1]) * 1.96 * np.sqrt(r.pairs_found)
    ) / r.pairs_expected


def fmt(r):
    return f"{r.found_over_expected:.2f}" + (
        f" ({int(r.pairs_found)})" if r.pairs_found < 10 else ""
    )


def known(a, j):
    return select(
        a,
        "known",
        "random",
        "yeast" if j == 1 else "ecoli",
        "random, " + ("yeast" if j == 2 else "E. coli") + " composition",
    )


def log(tag, q):
    print(
        tag,
        " ".join(
            f"{v:.2f} ({n:g}/{e:g})"
            for v, n, e in zip(q.found_over_expected, q.pairs_found, q.pairs_expected)
        ),
    )
