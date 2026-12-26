#!/usr/bin/env python3
"""Of the chance pairs a score-length search finds, how many come from a query shorter than l(x)?

    python short_query_pairs.py --hits OUT.csv.gz --queries Q.fasta --database DB.fasta \
        --fit DB.fit.csv

l(x) is the mean length of chance regions with score x, read from the fit CSV. When it is longer
than the query, no place is counted for the region, and the E-value uses one place instead.
Prints, for E <= 10, 1 and 0.1:
  pairs               query-target pairs found
  longer_than_query   those whose best region has l(x) longer than the query
  longest_such_query  the longest query among them, in residues
  ratio               found over expected of all queries, then of those under 150 residues
  ratio_two_floors    the same two if at least one place were counted in the query and,
                      separately, at least one in the database. An estimate: the E-values are
                      worked out again from the CSV, with the K and r_database of the fit as it is.
Pairs of a query with its own source protein are counted too.
"""

import argparse
import csv
import gzip
import math
import sys
from collections import Counter

from found_over_expected import CUTOFFS
from make_queries import read_fasta

SHORT = 150


class Fit:
    """K, r_database and l(x) of one fit CSV, and the places they count in one database."""

    def __init__(self, path, database_lengths):
        with open(path, newline="") as f:
            rows = [r for r in csv.DictReader(f) if r["mean_region_length"]]
        self.k, self.r_database, self.width = (
            float(rows[0][name]) for name in ("k", "r_database", "bin_width")
        )
        self.ell = {
            round(float(r["x"]) / self.width): float(r["mean_region_length"]) for r in rows
        }
        self.lengths = Counter(database_lengths)
        self.database_places = {}

    def nats(self, bits):
        return (float(bits) * math.log(2) + math.log(self.k)) / self.r_database

    def region_length(self, x):
        """l(x) as the search reads it: flat below the CSV's bins, a line above them."""
        score_bin = math.floor(x / self.width + 1e-9)
        last = max(self.ell)
        if score_bin > last:
            return self.ell[last] + (self.ell[last] - self.ell[last - 1]) * (score_bin - last)
        return self.ell[max(score_bin, min(self.ell))]

    def two_floors(self, x, query_length):
        """The E-value with a floor of one place on each side."""
        ell = self.region_length(x)
        if ell not in self.database_places:
            places = sum(n * max(0, length - ell + 1) for length, n in self.lengths.items())
            self.database_places[ell] = max(1, places)
        places = max(1, query_length - ell + 1) * self.database_places[ell]
        return self.k * places * math.exp(-self.r_database * x)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for name in ("--hits", "--queries", "--database", "--fit"):
        parser.add_argument(name, required=True)
    args = parser.parse_args()
    csv.field_size_limit(sys.maxsize)
    lengths = {name: len(sequence) for name, sequence in read_fasta(args.queries)}
    fit = Fit(args.fit, (len(s) for _, s in read_fasta(args.database)))

    best, repaired = {}, {}  # (query, target) to (E, l(x) of the region) and to E
    with gzip.open(args.hits, "rt", newline="") as f:
        for row in csv.DictReader(f):
            pair, evalue = (row["query_name"], row["target_name"]), float(row["region_evalue"])
            ell, again = 0.0, evalue
            if row["region_ka_bits"] and row["region_ka_evalue"]:
                x = fit.nats(row["region_ka_bits"])
                ell, again = fit.region_length(x), fit.two_floors(x, lengths[pair[0]])
            best[pair] = min(best.get(pair, (math.inf, 0.0)), (evalue, ell))
            repaired[pair] = min(repaired.get(pair, math.inf), again)

    n_short = sum(length < SHORT for length in lengths.values())

    def ratios(queries, cutoff):
        short = sum(lengths[q] < SHORT for q in queries)
        return f"{len(queries) / cutoff / len(lengths):.2f}\t{short / cutoff / n_short:.2f}"

    print(
        "cutoff\tpairs\tlonger_than_query\tlongest_such_query\tratio\tratio_under_150\t"
        "ratio_two_floors\tratio_two_floors_under_150"
    )
    for cutoff in CUTOFFS:
        found = [(q, ell) for (q, _), (evalue, ell) in best.items() if evalue <= cutoff]
        past = [lengths[q] for q, ell in found if ell >= lengths[q] + 1]
        again = [q for (q, _), evalue in repaired.items() if evalue <= cutoff]
        print(cutoff, len(found), len(past), max(past, default=0),
              ratios([q for q, _ in found], cutoff), ratios(again, cutoff), sep="\t")  # fmt: skip


if __name__ == "__main__":
    main()
