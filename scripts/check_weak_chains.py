"""Are the shuffle pairs that only chaining lets through chains of weak regions?

Reads the release 0.6.1 check's CSVs (`scripts/release_0_6_1_check.sbatch`): for each alphabet,
the 0.6.1 search without chaining and with chaining. A pair "only chaining lets through" is a
query against a shuffled target whose lowest E-value is at most 10 with chaining and above 10
without it.

For each such pair it takes the chained row that gives the pair its lowest E-value, finds that
chain's member regions among the rows of the search without chaining, and rebuilds the chain's
summed score t from them, the way `chain_regions` does:

    x_i = lambda_i S_i - ln(K m n_t) = bits_i ln 2 - ln m - ln n_t

(a region's bits are (lambda S - ln K) / ln 2), where m is the query's length and n_t the
target's. Then it compares, for r members:

* the formula kmerseek uses, P = e^-t t^(r-1) / (r! (r-1)!), times the number of targets,
  which must equal the chained row's E-value (a check that the members were found right);
* the true chance that r regions of unrelated sequences sum to t or more, from random draws:
  the r best scores of unrelated sequences are -ln of the first r arrival times of a Poisson
  process of rate 1 (the Karlin-Altschul model the formula is the large-t form of).

It does the same for every chain in the searches at gap 30 and gap 100, and writes one row per
chain: summed score, written E-value, E-value from the true chance, and whether the chain is
one of those that keeps a shuffle pair only chaining lets through.

The true chance comes from 4 million draws, so the smallest E-value it can give above 0 is one
draw times the number of targets: 525 / 4,000,000, about 1.3e-4. An `e_true` of 0 means that no
draw summed to t or more, not that the E-value is 0. Values are written unrounded, because
rounding to 4 decimals would turn a small E-value into 0.

Usage: check_weak_chains.py <folder with the CSVs> <query FASTA> <decoy FASTA> <out TSV>
"""

import math
import sys

import numpy as np
import polars as pl
import screed

ALPHABETS = [("hp_lehninger2", 15), ("gbmr4", 10), ("protein20", 5)]
CAP = 10.0
N_DRAWS = 4_000_000


def lengths(*fastas):
    return {r.name: len(r.sequence) for f in fastas for r in screed.open(f)}


def read(path):
    return pl.read_csv(path, infer_schema_length=None).with_columns(
        pl.col("region_evalue").cast(pl.Float64, strict=False).fill_null(math.inf)
    )


def lowest(df):
    return df.group_by("query_name", "target_name").agg(
        pl.col("region_evalue").min().alias("e")
    )


def formula_p(t, r):
    return math.exp(-t + (r - 1) * math.log(t) - math.lgamma(r + 1) - math.lgamma(r))


def true_p(t, r, rng, cache={}):
    if r not in cache:
        arrivals = np.cumsum(rng.exponential(size=(N_DRAWS, r)), axis=1)
        cache[r] = np.sort(-np.log(arrivals).sum(axis=1))
    sums = cache[r]
    return 1 - np.searchsorted(sums, t) / len(sums)


def chains(folder, alphabet, k, mode, length, rng):
    """Every chained row of one search, with its summed score t rebuilt from its members."""
    base = f"{folder}/{alphabet}.k{k}.new"
    span = ["region_start", "region_end", "target_start", "target_end"]
    pair = ["query_name", "target_name"]
    full = read(f"{base}.nochain.csv")
    best = lowest(full).rename({"e": "e_without_chaining"})
    plain = full.select(*pair, *span, "region_ka_bits")
    chained = read(f"{base}.{mode}.csv")
    rows = (
        chained.filter(pl.col("region_n_chained") > 1)
        .select(*pair, *span, "region_n_chained", "region_evalue", "db_n_targets")
        .with_row_index("chain")
    )
    inside = [
        pl.col(f"{c}_m") >= pl.col(c) for c in ("region_start", "target_start")
    ] + [pl.col(f"{c}_m") <= pl.col(c) for c in ("region_end", "target_end")]
    ln_len = lambda c: pl.col(c).replace_strict(length).cast(pl.Float64).log()
    x = (
        pl.col("region_ka_bits") * math.log(2)
        - ln_len("query_name")
        - ln_len("target_name")
    )
    table = (
        rows.join(plain, on=pair, suffix="_m")
        .filter(*inside)
        .group_by("chain", maintain_order=True)
        .agg(
            pl.len().alias("n_found"),
            pl.all().exclude(span).first(),
            x.sum().alias("t"),
        )
        .join(best, on=pair)
    )
    # A member found twice (two rows of the search without chaining inside one chain's span)
    # makes t wrong; those chains are counted and left out.
    found_wrong = table.filter(pl.col("n_found") != pl.col("region_n_chained")).height
    table = table.filter(pl.col("n_found") == pl.col("region_n_chained"))
    checks = [
        math.isclose(formula_p(t, r) * n, e, rel_tol=1e-6)
        for t, r, n, e in table.select(
            "t", "region_n_chained", "db_n_targets", "region_evalue"
        ).rows()
    ]
    assert all(checks), "a rebuilt t does not give the written E-value"
    e_true = [
        true_p(t, r, rng) * n
        for t, r, n in table.select("t", "region_n_chained", "db_n_targets").rows()
    ]
    return found_wrong, table.with_columns(
        pl.Series("e_true", e_true),
        pl.lit(alphabet).alias("alphabet"),
        pl.lit(mode).alias("mode"),
        pl.col("target_name").str.contains("_shuf").alias("shuffle"),
        (pl.col("region_evalue") <= CAP).alias("pair_kept"),
    )


def main(folder, queries, decoys, out_tsv):
    length = lengths(queries, decoys)
    rng = np.random.default_rng(1)
    tables = []
    for alphabet, k in ALPHABETS:
        for mode in ("chain30", "chain100"):
            found_wrong, table = chains(folder, alphabet, k, mode, length, rng)
            print(
                f"{alphabet} {mode}: {table.height} chains used, {found_wrong} left out"
            )
            tables.append(table)
    table = pl.concat(tables).with_columns(
        (pl.col("t") < pl.col("region_n_chained") - 1).alias("below_formula_peak"),
        # The pairs only chaining lets through: a shuffle, kept with chaining, above 10 without.
        (
            pl.col("shuffle")
            & (pl.col("e_without_chaining") > CAP)
            & (pl.col("region_evalue") <= CAP)
        ).alias("only_chaining_keeps"),
    )
    keep = [
        "alphabet",
        "mode",
        "query_name",
        "target_name",
        "region_n_chained",
        "t",
        "region_evalue",
        "e_true",
        "e_without_chaining",
        "below_formula_peak",
        "only_chaining_keeps",
    ]
    table.select(keep).sort("alphabet", "mode", "t").write_csv(out_tsv, separator="\t")
    with pl.Config(tbl_rows=-1, tbl_cols=-1, tbl_width_chars=200):
        print(
            table.group_by("alphabet", "mode", maintain_order=True).agg(
                pl.len().alias("chains"),
                pl.col("below_formula_peak").sum().alias("t_below_peak"),
                (pl.col("below_formula_peak") & (pl.col("region_evalue") <= CAP))
                .sum()
                .alias("t_below_peak_and_e10"),
                pl.col("region_evalue")
                .filter(pl.col("below_formula_peak"))
                .min()
                .alias("lowest_e_below_peak"),
                pl.col("only_chaining_keeps").sum().alias("only_chaining_keeps"),
                pl.col("t")
                .filter(pl.col("only_chaining_keeps"))
                .min()
                .alias("lowest_t_of_those"),
                (pl.col("only_chaining_keeps") & (pl.col("e_true") <= CAP))
                .sum()
                .alias("of_those_true_e10"),
            )
        )


if __name__ == "__main__":
    main(*sys.argv[1:])
