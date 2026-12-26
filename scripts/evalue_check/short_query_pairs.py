#!/usr/bin/env python3
"""Of the chance pairs a score-length search finds, how many come from a query shorter than l(x)?

    python short_query_pairs.py --hits OUT.csv.gz --queries Q.fasta --fit DB.fit.csv

l(x) is the mean length of chance regions with score x, read from the fit CSV. When it is longer
than the query, no place is counted for the region, and the E-value uses one place instead.
Prints, for E <= 10, 1 and 0.1: all pairs, the pairs whose best region is such a one, the longest
query among those, and found over expected of all queries with and without them. Pairs of a query
with its own source protein are not left out, so do not use it for shuffled queries on their own
proteome when that matters.
"""

import argparse
import csv
import gzip
import math
import sys

from found_over_expected import CUTOFFS
from make_queries import read_fasta


def best_regions(path, k, r_database):
    """(query, target) to (lowest region_evalue, that region's x or None without bits)."""
    best = {}
    with gzip.open(path, "rt", newline="") as f:
        for row in csv.DictReader(f):
            pair, evalue = (row["query_name"], row["target_name"]), float(row["region_evalue"])
            if pair not in best or evalue < best[pair][0]:
                bits = row["region_ka_bits"]
                x = (float(bits) * math.log(2) + math.log(k)) / r_database if bits else None
                best[pair] = evalue, x
    return best


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for name in ("--hits", "--queries", "--fit"):
        parser.add_argument(name, required=True)
    args = parser.parse_args()
    csv.field_size_limit(sys.maxsize)
    lengths = {name: len(sequence) for name, sequence in read_fasta(args.queries)}
    with open(args.fit, newline="") as f:
        fit = list(csv.DictReader(f))
    width = float(fit[0]["bin_width"])
    ell = {
        round(float(r["x"]) / width): float(r["mean_region_length"])
        for r in fit
        if r["mean_region_length"]
    }
    best = best_regions(args.hits, float(fit[0]["k"]), float(fit[0]["r_database"]))
    print("cutoff\tpairs\tlonger_than_query\tlongest_such_query\tratio_all\tratio_without")
    for cutoff in CUTOFFS:
        found = [(q, x) for (q, _), (e, x) in best.items() if e <= cutoff]
        short = [
            lengths[q]
            for q, x in found
            if x is not None and ell.get(int(x / width), max(ell.values())) >= lengths[q] + 1
        ]
        expected = cutoff * len(lengths)
        ratios = len(found) / expected, (len(found) - len(short)) / expected
        print(cutoff, len(found), len(short), max(short, default=0), *(f"{r:.2f}" for r in ratios), sep="\t")


if __name__ == "__main__":
    main()
