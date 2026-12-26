#!/usr/bin/env python3
"""Count query-target pairs by E-value cutoff and query length, over the number expected.

    python found_over_expected.py --hits base.A.csv --queries Q.fasta KEY=VALUE ... > rows.csv

A pair counts at cutoff c when its lowest region_evalue is at or below c. Expected is c times
the queries in the group, also those with no hit. 1 means the E-values are right; above 1 means
they are too low. Each KEY=VALUE fills a column of that name in every row. The columns are those
of found_over_expected_all_runs.csv, then measured_on and kmerseek_commit.
"""

import argparse
import csv
import math
import sys
from collections import Counter

from make_queries import read_fasta

CUTOFFS = (100, 10, 1, 0.1)
GROUPS = (("under 150", 150), ("150-299", 300), ("300-499", 500), ("500+", math.inf))
COLUMNS = (
    "run,stem,alphabet,k,query_kind,query_species,query_subset,database,rule,fit,"
    "min_shared_kmers,max_evalue_kept,cutoff,query_length_group,n_queries,pairs_found,"
    "pairs_expected,found_over_expected,pairs_left_out_note,measured_on,kmerseek_commit"
).split(",")


def length_group(length):
    return next(label for label, end in GROUPS if length < end)


def lowest_evalues(rows):
    """(query, target) to the lowest region_evalue; rows with no E-value do not count."""
    lowest = {}
    for row in rows:
        evalue = float(row["region_evalue"] or "nan")
        pair = row["query_name"], row["target_name"]
        if evalue < lowest.get(pair, math.inf):
            lowest[pair] = evalue
    return lowest


def table(lowest, lengths):
    """Rows of (cutoff, group, queries, found, expected, ratio); lengths is {query: residues}."""
    strangers = {q for q, _ in lowest} - set(lengths)
    if strangers:
        raise ValueError(f"hits from queries not in the query file: {sorted(strangers)[:3]}")
    group = {q: length_group(n) for q, n in lengths.items()}
    queries = Counter(group.values())
    queries["all"] = len(lengths)
    found = Counter()
    for (query, _), evalue in lowest.items():
        for cutoff in CUTOFFS:
            if evalue <= cutoff:
                found[cutoff, "all"] += 1
                found[cutoff, group[query]] += 1
    return [
        (c, g, queries[g], found[c, g], c * queries[g], found[c, g] / (c * queries[g]))
        for c in CUTOFFS
        for g in ("all", *(label for label, _ in GROUPS))
        if queries[g]
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--hits", required=True)
    parser.add_argument("--queries", required=True)
    parser.add_argument("values", nargs="*", metavar="KEY=VALUE")
    args = parser.parse_args()
    fixed = dict(v.split("=", 1) for v in args.values)
    if set(fixed) - set(COLUMNS):
        parser.error(f"not a column: {set(fixed) - set(COLUMNS)}")
    csv.field_size_limit(sys.maxsize)
    records = read_fasta(args.queries)
    lengths = {h: len(s) for h, s in records}
    if len(lengths) != len(records):
        parser.error("two queries share a name")
    with open(args.hits, newline="") as f:
        lowest = lowest_evalues(csv.DictReader(f))
    out = csv.DictWriter(sys.stdout, COLUMNS, lineterminator="\n")
    out.writeheader()
    for cutoff, group, n, found, expected, ratio in table(lowest, lengths):
        out.writerow(fixed | {
            "cutoff": cutoff, "query_length_group": group, "n_queries": n,
            "pairs_found": found, "pairs_expected": f"{expected:g}",
            "found_over_expected": f"{ratio:.4f}", "pairs_left_out_note": "none",
        })


if __name__ == "__main__":
    main()
