#!/usr/bin/env python3
"""Chance and real pairs in the searches of scripts/chain_evalue_proteomes.sbatch, before and
after chains use the database's residues for their E-value.

A pair counts at a cutoff c when its lowest region_evalue is at most c. In a search with
shuffled queries every pair is chance. If E-values are right, a query finds c of them, spread
over the targets by length: a target of n_t residues gets c n_t / n (n: the database's
residues), because E = K m n e^(-lambda S) is n / n_t times what the target alone would get. The
old build's chains were expected at c / (number of targets) for every target, whatever its
length. A row with no Karlin-Altschul E-value (region_evalue_source run_step) follows this only
closely.

Reads <folder>/<alphabet>.k<k>.<query>.<target>.<old|new>.<mode>.csv and writes
  counts.tsv   pairs at E <= 10, 1 and 0.001 by target length, with the number expected
               (shuffled queries only; empty for real ones)
  chains.tsv   every chained row of either build, with both E-values (empty: not made)
  pairs.tsv    every pair on different sides of a cutoff in the two builds
Exits non-zero when the searches without chaining differ between the builds, or when chaining
loses a pair or raises its lowest E-value.

Searches are written at --max-evalue 10, so a chain of a pair with no E-value of 10 or less is
not seen.

Usage: score_proteome_chains.py <folder> <E. coli FASTA> <yeast FASTA> <number of queries, 0: all>
"""

import filecmp
import sys
from pathlib import Path

import polars as pl
import screed

ALPHABETS = [("hp_lehninger2", 15), ("gbmr4", 10), ("protein20", 5)]
SEARCHES = [
    ("ecoli_shuffled", "yeast"),
    ("yeast_shuffled", "ecoli"),
    ("ecoli", "yeast"),
]
MODES = ("nochain", "chain30", "chain100")
CUTOFFS = (10.0, 1.0, 1e-3)
# Target lengths, residues: up to and including each number.
LENGTHS = (200, 400, 800)
LABELS = ("1-200", "201-400", "401-800", "801+")
PAIR = ["query_name", "target_name"]
SPAN = ["region_start", "region_end", "target_start", "target_end", "region_n_chained"]


def length_bin(column):
    return column.cut(LENGTHS, labels=LABELS).cast(pl.String)


def read_targets(fasta):
    """Each target's length and length bin."""
    rows = [(r.name, len(r.sequence)) for r in screed.open(str(fasta))]
    table = pl.DataFrame(rows, schema=["target_name", "n_t"], orient="row")
    assert table["target_name"].is_unique().all()
    return table.with_columns(length_bin(pl.col("n_t")).alias("target_length"))


def read_hits(path):
    """The columns used here, as text turned to numbers, so a search with no hits (an empty
    file, or a header alone) reads as an empty table with the same types."""
    columns = [*PAIR, *SPAN, "region_evalue"]
    if Path(path).stat().st_size == 0:
        table = pl.DataFrame(schema=dict.fromkeys(columns, pl.String))
    else:
        table = pl.read_csv(path, columns=columns, infer_schema=False)
    return table.with_columns(
        pl.col(SPAN).cast(pl.Int64), pl.col("region_evalue").cast(pl.Float64)
    )


def lowest(hits):
    return hits.group_by(PAIR).agg(pl.col("region_evalue").min().alias("e"))


def count(pairs, targets, n_queries, shuffled):
    """Pairs at each cutoff by target length, and the number expected by chance."""
    sizes = targets.group_by("target_length").agg(
        pl.len().alias("targets"), pl.col("n_t").sum().alias("residues")
    )
    pairs = pairs.join(targets, on="target_name", how="left", validate="m:1")
    assert pairs["n_t"].null_count() == 0, "a hit on a protein that is not in the FASTA"
    tables = []
    for cutoff in CUTOFFS:
        found = (
            pairs.filter(pl.col("e") <= cutoff)
            .group_by("target_length")
            .agg(pl.len().alias("pairs"))
        )
        share = pl.col("residues") / targets["n_t"].sum()
        tables.append(
            sizes.join(found, on="target_length", how="left").with_columns(
                pl.col("pairs").fill_null(0),
                pl.lit(cutoff).alias("cutoff"),
                (share * n_queries * cutoff if shuffled else pl.lit(None))
                .cast(pl.Float64)
                .alias("expected"),
            )
        )
    return pl.concat(tables)


def compare(old, new, keys, value):
    """Rows of either build side by side, `old` and `new` empty where a build has none."""
    return old.rename({value: "e_old"}).join(
        new.rename({value: "e_new"}), on=keys, how="full", coalesce=True
    )


def main(folder, ecoli, yeast, n_queries):
    folder, n_queries = Path(folder), int(n_queries)
    targets = {"ecoli": read_targets(ecoli), "yeast": read_targets(yeast)}
    counts, chain_rows, pair_rows, failures = [], [], [], []
    for alphabet, k in ALPHABETS:
        for query, target in SEARCHES:
            shuffled = query.endswith("_shuffled")
            n = n_queries or targets[query.removesuffix("_shuffled")].height
            base = folder / f"{alphabet}.k{k}.{query}.{target}"
            setting = {"alphabet": alphabet, "query": query, "target": target}
            if not filecmp.cmp(
                f"{base}.old.nochain.csv", f"{base}.new.nochain.csv", False
            ):
                failures.append(f"{setting}: the searches without chaining differ")
            plain = lowest(read_hits(f"{base}.new.nochain.csv"))
            for mode in MODES:
                hits = {b: read_hits(f"{base}.{b}.{mode}.csv") for b in ("old", "new")}
                pairs = {b: lowest(h) for b, h in hits.items()}
                labels = [
                    pl.lit(v).alias(c) for c, v in {**setting, "mode": mode}.items()
                ]
                for build, table in pairs.items():
                    counts.append(
                        count(table, targets[target], n, shuffled).select(
                            *labels, pl.lit(build).alias("build"), pl.all()
                        )
                    )
                    kept = plain.join(table, on=PAIR, how="left", suffix="_chained")
                    worse = kept.filter(
                        pl.col("e_chained").is_null()
                        | (pl.col("e_chained") > pl.col("e"))
                    ).height
                    if worse:
                        failures.append(
                            f"{setting} {mode} {build}: {worse} pairs got worse"
                        )
                chains = {
                    b: h.filter(pl.col("region_n_chained") > 1) for b, h in hits.items()
                }
                changed = compare(
                    chains["old"], chains["new"], PAIR + SPAN, "region_evalue"
                )
                chain_rows.append(changed.select(*labels, pl.all()))
                both = compare(pairs["old"], pairs["new"], PAIR, "e")
                crosses = pl.any_horizontal(
                    (pl.col("e_old").fill_null(float("inf")) <= c)
                    != (pl.col("e_new").fill_null(float("inf")) <= c)
                    for c in CUTOFFS
                )
                pair_rows.append(both.filter(crosses).select(*labels, pl.all()))
    order = ["alphabet", "query", "mode", "query_name", "target_name"]
    counts = pl.concat(counts).sort(
        "alphabet",
        "query",
        pl.col("mode").replace_strict({m: i for i, m in enumerate(MODES)}),
        pl.col("build").replace_strict({"old": 0, "new": 1}),
        -pl.col("cutoff"),
        pl.col("target_length").replace_strict({b: i for i, b in enumerate(LABELS)}),
    )
    counts.write_csv(folder / "counts.tsv", separator="\t")
    pl.concat(chain_rows).sort(*order, "region_start").write_csv(
        folder / "chains.tsv", separator="\t"
    )
    pl.concat(pair_rows).sort(order).write_csv(folder / "pairs.tsv", separator="\t")
    total = counts.group_by(
        "alphabet", "query", "mode", "build", "cutoff", maintain_order=True
    ).agg(
        pl.col("pairs").sum(),
        pl.when(pl.col("expected").count() > 0).then(pl.col("expected").sum()),
    )
    with pl.Config(tbl_rows=-1, tbl_width_chars=200):
        print(total)
    if failures:
        sys.exit("CHECK FAILED:\n" + "\n".join(failures))
    print(
        "check passed: the builds agree without chaining, and chaining made no pair worse"
    )


if __name__ == "__main__":
    main(*sys.argv[1:])
