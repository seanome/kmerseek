"""Does each chain's E-value match the chance of its summed score, and are the shuffle pairs
that only chaining lets through chains of weak regions?

Reads the CSVs of `scripts/chain_evalue_check.sbatch` (or of `release_0_6_1_check.sbatch`): for
each alphabet, one build's search without chaining and with chaining. A pair "only chaining
lets through" is a query against a shuffled target whose lowest E-value is at most 10 with
chaining and above 10 without it.

For every chained row it finds the chain's member regions among the rows of the search without
chaining and rebuilds the chain's summed score t from them, the way `chain_regions` does:

    x_i = lambda_i S_i - ln(K m n_t) = bits_i ln 2 - ln m - ln n_t

(a region's bits are (lambda S - ln K) / ln 2), where m is the query's length and n_t the
target's. The members are rows that lie inside the chain's span on both proteins, but a region
on another diagonal can lie there too, so the members are the region_n_chained of them that run
one after another (each starting after the previous one ends, on both proteins) from the
chain's start to its end and whose t gives the written E-value. Then it compares, for r
members:

* the chance the build uses, times the number of targets, which equals the chained row's
  E-value by the choice of members above: `exact` (kmerseek after 0.6.1) or `large_t` (up to
  0.6.1, e^-t t^(r-1) / (r! (r-1)!)), both from chain_chance.py;
* the large-t form's E-value, whichever the build uses;
* the true chance that unrelated sequences give r regions, each with a summed-score term above
  0, that sum to t or more, from random draws: the r best scores of unrelated sequences are -ln
  of the first r arrival times of a Poisson process of rate 1 (the Karlin-Altschul model).
  `chain_regions` only chains regions whose term is above 0, so a draw whose r-th best score
  is 0 or less counts as no chain. The draws for r members are seeded by r, so they do not
  depend on the order chains are read in.

It does this for every chain in the searches at gap 30 and gap 100, and writes one row per
chain, sorted by alphabet, setting, t, query, target and start: summed score, written E-value,
E-value from the large-t form, E-value from the true chance, and whether the chain is a shuffle
pair's row at E <= 10 when the pair's lowest E-value without chaining is above 10. A chain whose members cannot be found is
printed and written to `<out TSV without .tsv>_left_out.tsv`; no file is written when there is
none.

The true chance comes from 4 million draws, so the smallest E-value it can give above 0 is one
draw times the number of targets: 525 / 4,000,000, about 1.3e-4. An `e_true` of 0 means that no
draw summed to t or more, not that the E-value is 0. Values are written unrounded, because
rounding to 4 decimals would turn a small E-value into 0.

Usage: check_weak_chains.py <folder with the CSVs> <query FASTA> <decoy FASTA> <out TSV>
           [<build: new or old> <chance: exact or large_t>]     (default: new exact)

The table of the 0.6.1 release check, docs/release-0.6.1/check_56844794_chains.tsv, was written
by this script as of release 0.6.1; `new large_t` on that check's CSVs gives its values.
"""

import itertools
import math
import sys

import numpy as np
import polars as pl
import screed

from chain_chance import exact_p, large_t_p

ALPHABETS = [("hp_lehninger2", 15), ("gbmr4", 10), ("protein20", 5)]
CAP = 10.0
CHANCES = {"exact": exact_p, "large_t": large_t_p}
N_DRAWS = 4_000_000
PAIR = ["query_name", "target_name"]
SPAN = ["region_start", "region_end", "target_start", "target_end"]
SCHEMA = {
    "alphabet": pl.String,
    "mode": pl.String,
    "query_name": pl.String,
    "target_name": pl.String,
    **{c: pl.Int64 for c in SPAN},
    "region_n_chained": pl.Int64,
    "db_n_targets": pl.Int64,
    "region_evalue": pl.Float64,
    "e_without_chaining": pl.Float64,
    "t": pl.Float64,
    "e_large_t": pl.Float64,
    "e_true": pl.Float64,
}
SORT = ["alphabet", "mode", "t", "query_name", "target_name", "region_start"]


def lengths(*fastas):
    return {r.name: len(r.sequence) for f in fastas for r in screed.open(f)}


def read(path):
    return pl.read_csv(path, infer_schema_length=None).with_columns(
        pl.col("region_evalue").cast(pl.Float64, strict=False).fill_null(math.inf)
    )


def chain_sums(r):
    """Sorted summed scores of the r best regions of unrelated sequences, N_DRAWS of them, from
    draws seeded by r. A draw whose r-th best score is 0 or less, which `chain_regions` would not
    chain, is -inf.
    """
    rng = np.random.default_rng([1, r])
    arrivals = np.cumsum(rng.exponential(size=(N_DRAWS, r)), axis=1)
    sums = -np.log(arrivals).sum(axis=1)
    sums[arrivals[:, -1] >= 1] = -np.inf
    return np.sort(sums)


def true_p(t, r, sums_by_r):
    """Chance of a chain of r regions summing to t or more; draws are made once per r."""
    if r not in sums_by_r:
        sums_by_r[r] = chain_sums(r)
    sums = sums_by_r[r]
    return 1 - np.searchsorted(sums, t) / len(sums)


def candidates(full, length):
    """The rows of the search without chaining, by pair, in (query start, target start) order,
    each with its span and its term x = bits ln 2 - ln m - ln n_t (None without bits).
    """
    by_pair = {}
    for row in full.sort("region_start", "target_start").iter_rows(named=True):
        q, t, bits = row["query_name"], row["target_name"], row["region_ka_bits"]
        x = (
            None
            if bits is None
            else bits * math.log(2) - math.log(length[q] * length[t])
        )
        by_pair.setdefault((q, t), []).append({**{c: row[c] for c in SPAN}, "x": x})
    return by_pair


def inside(region, chain):
    return (
        region["region_start"] >= chain["region_start"]
        and region["target_start"] >= chain["target_start"]
        and region["region_end"] <= chain["region_end"]
        and region["target_end"] <= chain["target_end"]
    )


def runs_from_start_to_end(members, chain):
    first, last = members[0], members[-1]
    return (
        (first["region_start"], first["target_start"])
        == (chain["region_start"], chain["target_start"])
        and (last["region_end"], last["target_end"])
        == (chain["region_end"], chain["target_end"])
        and all(
            b["region_start"] >= a["region_end"]
            and b["target_start"] >= a["target_end"]
            for a, b in zip(members, members[1:])
        )
    )


def member_t(chain, rows, chance):
    """The chain's summed score t from its members among `rows` (those inside its span, in
    query order); None when no set of members, or more than one t, gives its E-value."""
    r, n, e = chain["region_n_chained"], chain["db_n_targets"], chain["region_evalue"]
    found = set()
    for members in itertools.combinations(rows, r):
        # chain_regions joins a region only when its own term is above 0.
        if any(m["x"] is None or m["x"] <= 0 for m in members):
            continue
        if not runs_from_start_to_end(members, chain):
            continue
        t = sum(m["x"] for m in members)
        if math.isclose(chance(t, r) * n, e, rel_tol=1e-6):
            found.add(t)
    return found.pop() if len(found) == 1 else None


def chains(folder, alphabet, k, mode, length, sums_by_r, build, chance):
    """Every chained row of one search, with its summed score t rebuilt from its members, and
    the chained rows whose members could not be found."""
    base = f"{folder}/{alphabet}.k{k}.{build}"
    full = read(f"{base}.nochain.csv")
    best = {
        (q, t): e
        for q, t, e in full.group_by(PAIR).agg(pl.col("region_evalue").min()).rows()
    }
    by_pair = candidates(full, length)
    found, left_out = [], []
    chained = read(f"{base}.{mode}.csv").filter(pl.col("region_n_chained") > 1)
    for chain in chained.iter_rows(named=True):
        key = (chain["query_name"], chain["target_name"])
        rows = [x for x in by_pair[key] if inside(x, chain)]
        t = member_t(chain, rows, chance)
        record = {c: chain[c] for c in SCHEMA if c in chain}
        record.update(alphabet=alphabet, mode=mode, e_without_chaining=best[key], t=t)
        if t is None:
            left_out.append(record)
        else:
            r, n = chain["region_n_chained"], chain["db_n_targets"]
            record["e_large_t"] = large_t_p(t, r) * n
            record["e_true"] = true_p(t, r, sums_by_r) * n
            found.append(record)
    return pl.DataFrame(left_out, schema=SCHEMA), pl.DataFrame(found, schema=SCHEMA)


def main(folder, queries, decoys, out_tsv, build="new", chance="exact"):
    length = lengths(queries, decoys)
    sums_by_r = {}
    tables, left_outs = [], []
    for alphabet, k in ALPHABETS:
        for mode in ("chain30", "chain100"):
            left_out, table = chains(
                folder, alphabet, k, mode, length, sums_by_r, build, CHANCES[chance]
            )
            print(
                f"{alphabet} {mode}: {table.height} chains rebuilt, {left_out.height} not"
            )
            tables.append(table)
            left_outs.append(left_out)
    left_out = pl.concat(left_outs).sort(SORT[:2] + SORT[3:])
    if left_out.height:
        with pl.Config(tbl_rows=-1, tbl_width_chars=200, fmt_str_lengths=40):
            print(left_out)
        left_out.write_csv(
            str(out_tsv).removesuffix(".tsv") + "_left_out.tsv", separator="\t"
        )
    table = pl.concat(tables).with_columns(
        (pl.col("t") < pl.col("region_n_chained") - 1).alias("below_large_t_peak"),
        # The pairs only chaining lets through: a shuffle, kept with chaining, above 10 without.
        (
            pl.col("target_name").str.contains("_shuf")
            & (pl.col("e_without_chaining") > CAP)
            & (pl.col("region_evalue") <= CAP)
        ).alias("only_chaining_keeps"),
    )
    keep = [
        "alphabet",
        "mode",
        "query_name",
        "target_name",
        "region_start",
        "region_end",
        "region_n_chained",
        "t",
        "region_evalue",
        "e_large_t",
        "e_true",
        "e_without_chaining",
        "below_large_t_peak",
        "only_chaining_keeps",
    ]
    table.sort(SORT).select(keep).write_csv(out_tsv, separator="\t")
    with pl.Config(tbl_rows=-1, tbl_cols=-1, tbl_width_chars=200):
        print(
            table.group_by("alphabet", "mode", maintain_order=True).agg(
                pl.len().alias("chains"),
                pl.col("below_large_t_peak").sum().alias("t_below_peak"),
                (pl.col("below_large_t_peak") & (pl.col("region_evalue") <= CAP))
                .sum()
                .alias("t_below_peak_and_e10"),
                pl.col("region_evalue")
                .filter(pl.col("below_large_t_peak"))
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
