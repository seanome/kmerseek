#!/usr/bin/env python3
"""Chance pairs by target length, before and after chains use the database's residues.

Reads <folder>/counts.tsv, which scripts/score_proteome_chains.py writes, and keeps the searches
with shuffled queries, where every pair is chance. The two shuffled searches are added together.
Each table has one row for each alphabet (and all of those in the file added together, "all"),
cutoff, chaining setting and target length. It writes, into the same folder:
  table1_total_pairs.tsv   pairs found by each build against the number expected
  table2_added_pairs.tsv   pairs that chaining added, against the same number of added pairs
                           spread over the target lengths as the expected pairs are
Where both builds find fewer pairs than expected, new_is_closer in table 1 is "yes" when the new
build finds more chance pairs than the old one.

It also prints how far each build's added pairs are from that spread: the sum over the four
lengths of (added - added_if_by_share)^2 / added_if_by_share. This distance grows with the number
of added pairs too: twice as many with the same shares give twice the distance, so read it next
to added_old and added_new. It is not a test statistic: one query can be in many pairs, so the
pairs are not independent.

Usage: summarise_proteome_chains.py <folder>
"""

import sys
from pathlib import Path

import polars as pl

LENGTHS = ("1-200", "201-400", "401-800", "801+")
CUTOFFS = (10.0, 1.0)
QUERIES = ["ecoli_shuffled", "yeast_shuffled"]
MODES = ("chain30", "chain100")
GROUP = ["alphabet", "cutoff", "mode"]
KEYS = ["alphabet", "cutoff", "target_length"]


def read_counts(path):
    """The rows with shuffled queries at the cutoffs used, each once for its alphabet and once
    for all of them together."""
    counts = pl.read_csv(
        path,
        separator="\t",
        schema_overrides={"cutoff": pl.Float64, "expected": pl.Float64},
    ).filter(
        pl.col("query").str.ends_with("_shuffled"), pl.col("cutoff").is_in(CUTOFFS)
    )
    setting = ["alphabet", "query", "mode", "build", "target_length", "cutoff"]
    assert (
        not counts.select(setting).is_duplicated().any()
    ), "a setting is counted twice"
    settings = counts.group_by("alphabet").agg(pl.len().alias("rows"))
    searched = sorted(counts["query"].unique())
    assert searched == QUERIES, f"shuffled queries are {searched}, not {QUERIES}"
    wanted = len(QUERIES) * (len(MODES) + 1) * 2 * len(LENGTHS) * len(CUTOFFS)
    assert (
        settings["rows"] == wanted
    ).all(), f"an alphabet does not have {wanted} rows"
    assert (
        counts["expected"].null_count() == 0
    ), "a shuffled search has no expected number"
    plain = counts.filter(pl.col("mode") == "nochain").group_by(
        setting[:2] + setting[4:]
    )
    assert (
        plain.agg(pl.col("pairs").n_unique())["pairs"] == 1
    ).all(), "the builds differ without chaining"
    alone = plain.agg(pl.col("pairs").first().alias("alone"))
    kept = counts.join(alone, on=setting[:2] + setting[4:], validate="m:1")
    assert (kept["pairs"] >= kept["alone"]).all(), "chaining lost a pair"
    return pl.concat([counts, counts.with_columns(pl.lit("all").alias("alphabet"))])


def total_pairs(counts):
    """Table 1."""
    # `expected` is repeated for every mode and build, so it is added up over one of them.
    plain = (
        counts.filter(pl.col("mode") == "nochain", pl.col("build") == "new")
        .group_by(KEYS)
        .agg(pl.col("expected").sum(), pl.col("pairs").sum().alias("pairs_nochain"))
    )
    chained = (
        counts.filter(pl.col("mode").is_in(MODES))
        .group_by(*KEYS, "mode")
        .agg(
            pl.col("pairs")
            .filter(pl.col("build") == build)
            .sum()
            .alias(f"pairs_{build}")
            for build in ("old", "new")
        )
    )
    off_old = (pl.col("pairs_old") - pl.col("expected")).abs()
    off_new = (pl.col("pairs_new") - pl.col("expected")).abs()
    return (
        chained.join(plain, on=KEYS, how="left", validate="m:1")
        .with_columns(
            (pl.col("pairs_old") / pl.col("expected")).alias("old_over_expected"),
            (pl.col("pairs_new") / pl.col("expected")).alias("new_over_expected"),
            pl.when(off_new < off_old)
            .then(pl.lit("yes"))
            .when(off_new > off_old)
            .then(pl.lit("no"))
            .otherwise(pl.lit("same"))
            .alias("new_is_closer"),
        )
        .sort(
            pl.col("alphabet") == "all",
            "alphabet",
            -pl.col("cutoff"),
            pl.col("mode").replace_strict({m: i for i, m in enumerate(MODES)}),
            pl.col("target_length").replace_strict(
                {c: i for i, c in enumerate(LENGTHS)}
            ),
        )
        .select(
            *GROUP,
            "target_length",
            "expected",
            "pairs_nochain",
            "pairs_old",
            "pairs_new",
            "old_over_expected",
            "new_over_expected",
            "new_is_closer",
        )
    )


def added_pairs(table1):
    """Table 2, in the row order of table 1."""
    builds = ("old", "new")
    table = table1.select(
        *GROUP,
        "target_length",
        (pl.col("expected") / pl.col("expected").sum().over(GROUP)).alias(
            "expected_share"
        ),
        *(
            (pl.col(f"pairs_{b}") - pl.col("pairs_nochain")).alias(f"added_{b}")
            for b in builds
        ),
    )
    assert (
        table.select("added_old", "added_new").min_horizontal() >= 0
    ).all(), "chaining lost a pair"
    total = {b: pl.col(f"added_{b}").sum().over(GROUP) for b in builds}
    return table.with_columns(
        *(
            pl.when(total[b] > 0)
            .then(pl.col(f"added_{b}") / total[b])
            .alias(f"added_{b}_share")
            for b in builds
        ),
        *(
            (total[b] * pl.col("expected_share")).alias(f"added_{b}_if_by_share")
            for b in builds
        ),
    )


def distances(table2):
    """distance_old and distance_new for each alphabet, cutoff and mode; empty when chaining
    added no pair."""

    def distance(build):
        added, by_share = pl.col(f"added_{build}"), pl.col(f"added_{build}_if_by_share")
        return (
            pl.when(added.sum() > 0)
            .then(((added - by_share) ** 2 / by_share).sum())
            .alias(f"distance_{build}")
        )

    return table2.group_by(GROUP, maintain_order=True).agg(
        distance("old"), distance("new")
    )


def main(folder):
    folder = Path(folder)
    table1 = total_pairs(read_counts(folder / "counts.tsv"))
    table2 = added_pairs(table1)
    table1.write_csv(folder / "table1_total_pairs.tsv", separator="\t")
    table2.write_csv(folder / "table2_added_pairs.tsv", separator="\t")
    print(*GROUP, "distance_old", "distance_new", sep="\t")
    for *group, old, new in distances(table2).iter_rows():
        shown = ("not defined" if d is None else f"{d:.4f}" for d in (old, new))
        print(*group, *shown, sep="\t")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
