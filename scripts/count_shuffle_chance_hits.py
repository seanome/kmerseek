#!/usr/bin/env python3
"""Count chance hits among the shuffles of a release check, without chaining.

The release check (scripts/release_0_6_1_check.sbatch) searched the 25 BCL-2-like test
proteins against those 25 and 500 shuffles, 20 per protein, each keeping its protein's
counts of adjacent residue pairs; a shuffle is named "<protein name>_shuffle<n>". A
query's own 20 shuffles are left out: they keep short exact stretches of the query (see
the README paragraph that starts "Real proteins are not random"). That leaves
25 * 480 = 12,000 query-shuffle pairs.
The numbers of proteins and shuffles are counted from <job folder>/targets.fasta.

An E-value is the number of chance hits expected per query at that score or better, in a
database of 525 proteins, so with right E-values about 25 * E * 480/525 of those pairs
have a lowest E-value of E or less. Only pairs sharing at least 2 k-mers get an E-value
(the default --min-shared-kmers 2), so the counts are of those pairs; the TSV gives how
many there are.

    python scripts/count_shuffle_chance_hits.py <job folder> docs/release-0.6.1/check_56844794_chance_hits

reads <job folder>/targets.fasta and <job folder>/<alphabet>.k<k>.new.nochain.csv and writes <prefix>.tsv (counts) and
<prefix>_region_lengths.tsv (the lengths of the regions behind the hits at E <= 10).
"""

import sys

import polars as pl

ALPHABETS = (("hp_lehninger2", 15), ("gbmr4", 10), ("protein20", 5))
CUTOFFS = (10.0, 1.0, 0.1)


def first_word(column):
    return pl.col(column).str.split(" ").list.first()


def shuffle_rows(path):
    rows = pl.read_csv(path, infer_schema_length=None, columns=[
        "query_name", "target_name", "region_evalue", "region_length"])
    shuffles = rows.filter(pl.col("target_name").str.contains("_shuffle"))
    source = pl.col("target_name").str.replace(r"_shuffle\d+.*$", "")
    return shuffles.with_columns(
        pl.col("region_evalue").cast(pl.Float64, strict=False).fill_null(float("inf")),
        (first_word("query_name") == source.str.split(" ").list.first()).alias("own"))


def design(fasta):
    """Queries (the proteins that are not shuffles), targets, and shuffles per protein."""
    names = [line for line in open(fasta) if line.startswith(">")]
    shuffles = sum("_shuffle" in name for name in names)
    queries = len(names) - shuffles
    if not queries or shuffles % queries:
        sys.exit(f"{fasta}: {shuffles} shuffles do not divide evenly among {queries} proteins")
    return queries, len(names), shuffles // queries, shuffles


def counts(alphabet, k, rows, queries, targets, own, shuffles):
    other_shuffles = shuffles - own
    best = rows.group_by("query_name", "target_name", "own").agg(pl.col("region_evalue").min())
    other, own = best.filter(~pl.col("own")), best.filter(pl.col("own"))
    if other.height + own.height == 0:
        sys.exit(f"{alphabet}: no shuffle rows")
    return [{"alphabet": alphabet, "k": k, "max_evalue": x,
             "expected": round(queries * x * other_shuffles / targets, 2),
             "pairs_counted": other.filter(pl.col("region_evalue") <= x).height,
             "pairs_scored": other.height, "pairs_possible": queries * other_shuffles,
             "own_shuffle_pairs_left_out": own.filter(pl.col("region_evalue") <= x).height}
            for x in CUTOFFS]


def lengths(alphabet, k, rows):
    hits = rows.filter(~pl.col("own") & (pl.col("region_evalue") <= CUTOFFS[0]))["region_length"]
    return {"alphabet": alphabet, "k": k, "regions": hits.len(), "min": hits.min(),
            "q25": hits.quantile(0.25, "nearest"), "median": hits.quantile(0.5, "nearest"),
            "q75": hits.quantile(0.75, "nearest"), "max": hits.max(),
            "at_most_20_residues": int((hits <= 20).sum())}


def main(folder, prefix):
    count_rows, length_rows = [], []
    sizes = design(f"{folder}/targets.fasta")
    for alphabet, k in ALPHABETS:
        rows = shuffle_rows(f"{folder}/{alphabet}.k{k}.new.nochain.csv")
        count_rows += counts(alphabet, k, rows, *sizes)
        length_rows.append(lengths(alphabet, k, rows))
    pl.DataFrame(count_rows).write_csv(f"{prefix}.tsv", separator="\t")
    pl.DataFrame(length_rows).write_csv(f"{prefix}_region_lengths.tsv", separator="\t")


if __name__ == "__main__":
    main(*sys.argv[1:])
