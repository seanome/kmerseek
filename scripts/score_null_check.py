#!/usr/bin/env python3
"""Chance pairs found by shuffled queries without chaining, with E-values fitted on the
database's real sequences (the default) and on dipeptide-shuffled ones.

Reads the default searches of scripts/chain_evalue_proteomes.sbatch from OUT and the searches of
scripts/null_check_proteomes.sbatch from OUT_NULL. A pair counts at a cutoff when its lowest
region_evalue is at most the cutoff. Writes into OUT_NULL:
  null_check.tsv   pairs found and expected by alphabet (and the three added together, "all"),
                   cutoff and target length (and the four added together, "all")
  null_check_by_search.tsv   the same for each search and alphabet, all target lengths together
  fits.tsv         K and r_database of each fit, as the search logs print them, or "not found"
Prints found / expected for all pairs at E <= 10 under the shuffled fit, and the verdict by the
limits set before the run, 0.8 to 1.25.

Run from the folder the default searches were submitted from, which holds their Slurm logs:
    python scripts/score_null_check.py $OUT $OUT_NULL <E. coli FASTA> <yeast FASTA>
"""

import re
import sys
from pathlib import Path

import polars as pl

from score_proteome_chains import (
    ALPHABETS,
    LABELS,
    count,
    lowest,
    read_hits,
    read_targets,
)

DEFAULT_JOB = "56941518"
SEARCHES = [("ecoli_shuffled", "yeast"), ("yeast_shuffled", "ecoli")]
CUTOFFS = (10.0, 1.0)
LIMITS = (0.8, 1.25)
FITS = {"database": "database", "shuffled_dipeptide": "shuffled-dipeptide"}
KEYS = ["alphabet", "cutoff", "target_length"]
FOUND = [f"pairs_{fit}_fit" for fit in FITS]


def count_pairs(out, out_null, targets):
    """Pairs of each search under both fits, one row for each cutoff and target length."""
    tables = []
    for alphabet, k in ALPHABETS:
        for query, target in SEARCHES:
            base = f"{alphabet}.k{k}.{query}.{target}"
            paths = [
                out / f"{base}.new.nochain.csv",
                out_null / f"{base}.shuffled_dipeptide.nochain.csv",
            ]
            n_queries = targets[query.removesuffix("_shuffled")].height
            both = [
                count(lowest(read_hits(p)), targets[target], n_queries, True).select(
                    "target_length", "cutoff", "expected", pl.col("pairs").alias(name)
                )
                for p, name in zip(paths, FOUND)
            ]
            tables.append(
                both[0]
                .join(
                    both[1].drop("expected"),
                    on=["target_length", "cutoff"],
                    validate="1:1",
                )
                .with_columns(
                    pl.lit(alphabet).alias("alphabet"),
                    pl.lit(query).alias("query"),
                    pl.lit(target).alias("target"),
                )
            )
    return pl.concat(tables).filter(pl.col("cutoff").is_in(CUTOFFS))


def over_expected():
    return [
        (pl.col(name) / pl.col("expected")).alias(f"{name}_over_expected")
        for name in FOUND
    ]


def by_search(pairs):
    return (
        pairs.group_by("alphabet", "query", "target", "cutoff")
        .agg(pl.col("expected").sum().round(6), pl.col(*FOUND).sum())
        .with_columns(over_expected())
        .sort("alphabet", "query", "cutoff", descending=[False, False, True])
    )


def add_up(pairs):
    """Sums over the two searches, with rows for all alphabets and all target lengths."""
    pairs = pl.concat([pairs, pairs.with_columns(pl.lit("all").alias("alphabet"))])
    pairs = pl.concat([pairs, pairs.with_columns(pl.lit("all").alias("target_length"))])
    order = pl.Enum([*LABELS, "all"])
    return (
        pairs.group_by(KEYS)
        .agg(pl.col("expected").sum().round(6), pl.col(*FOUND).sum())
        .with_columns(over_expected())
        .sort(
            pl.col("alphabet") == "all",
            "alphabet",
            pl.col("cutoff"),
            pl.col("target_length").cast(order),
            descending=[False, False, True, False],
        )
        .select(*KEYS, "expected", *FOUND, *(f"{name}_over_expected" for name in FOUND))
    )


def logged_fits(paths, null):
    """(alphabet, target) to the (K, r_database) of a fit on `null` sequences that the searches
    in these logs print. A fit line belongs to the last target database named before it.
    """
    fit_line = re.compile(
        rf"^ *Karlin-Altschul: K (\S+), r_database (\S+) \(stored in the index: \d+ {null} queries"
    )
    fits, setting = {}, None
    for path in paths:
        for line in Path(path).read_text(errors="replace").splitlines():
            if named := re.search(r"^Target: .*/([^/.]+)\.([^/.]+)\.db$", line):
                setting = named.groups()
            elif found := fit_line.search(line):
                assert (
                    fits.setdefault(setting, found.groups()) == found.groups()
                ), setting
    return fits


def fits_table(out_null):
    logs = {
        "database": sorted(Path().glob(f"chain_evalue_proteomes_*{DEFAULT_JOB}_*.log")),
        "shuffled_dipeptide": sorted(out_null.glob("search.*.log")),
    }
    missing = ("not found", "not found")
    rows = []
    for alphabet, k in ALPHABETS:
        for target in ("ecoli", "yeast"):
            for fit, null in FITS.items():
                values = logged_fits(logs[fit], null).get((alphabet, target), missing)
                rows.append((alphabet, k, target, fit, *values))
    return pl.DataFrame(
        rows, schema=["alphabet", "k", "target", "fit", "K", "r_database"], orient="row"
    )


def main(out, out_null, ecoli, yeast):
    out, out_null = Path(out), Path(out_null)
    targets = {"ecoli": read_targets(ecoli), "yeast": read_targets(yeast)}
    pairs = count_pairs(out, out_null, targets)
    searches = by_search(pairs)
    searches.write_csv(out_null / "null_check_by_search.tsv", separator="\t")
    table = add_up(pairs)
    table.write_csv(out_null / "null_check.tsv", separator="\t")
    fits = fits_table(out_null)
    fits.write_csv(out_null / "fits.tsv", separator="\t")
    with pl.Config(tbl_rows=-1, tbl_cols=-1, tbl_width_chars=200):
        print(table, searches, fits, sep="\n")
    ratio = table.filter(
        pl.col("alphabet") == "all",
        pl.col("target_length") == "all",
        pl.col("cutoff") == 10,
    )["pairs_shuffled_dipeptide_fit_over_expected"].item()
    explained = LIMITS[0] <= ratio <= LIMITS[1]
    print(
        f"found / expected {ratio:.4f}:",
        "explained by the choice of fit" if explained else "not explained",
    )


if __name__ == "__main__":
    main(*sys.argv[1:])
