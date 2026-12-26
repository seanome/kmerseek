#!/usr/bin/env python3
"""Known-answer control for the closed-form K: random queries against a random database.

    python closed_form_control.py --hits OUT.csv --queries Q.fasta --fit DB.fit.csv --ksize 5

For a raw score s, the pairs whose best region scores at least s, over the regions the closed
form promises: the sum over queries of K m n e^(-lambda_database s). Raw score = matches minus
2 x mismatches. Printed for s0, s0 + 1 and s0 + 2, where s0 is the lowest score above k that at
least 30 pairs reach. `kmerseek search` wants two shared k-mers of a pair, which an exact run of
k positions does not give, so scores up to k are not all reported and cannot be counted.
The hits must come from a search with --max-evalue inf.
"""

import argparse
import csv
import math
import sys

from make_queries import read_fasta

MISMATCH_PENALTY = 2
MIN_PAIRS = 30


def best_scores(rows):
    """(query, target) to the highest raw score among the pair's regions."""
    best = {}
    for row in rows:
        mismatches = int(row["region_n_mismatches"])
        score = int(row["region_length"]) - (1 + MISMATCH_PENALTY) * mismatches
        pair = row["query_name"], row["target_name"]
        best[pair] = max(score, best.get(pair, score))
    return best


def control(scores, query_lengths, k, lam, residues, ksize):
    """[(s, pairs, expected, ratio)] at s0, s0 + 1 and s0 + 2."""
    def at_least(s):
        return sum(score >= s for score in scores)

    start = ksize + 1
    if at_least(start) < MIN_PAIRS:
        raise ValueError(f"fewer than {MIN_PAIRS} pairs score above k = {ksize}")
    out = []
    for s in range(start, start + 3):
        expected = k * sum(query_lengths) * residues * math.exp(-lam * s)
        out.append((s, at_least(s), expected, at_least(s) / expected))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--hits", required=True)
    parser.add_argument("--queries", required=True)
    parser.add_argument("--fit", required=True, help="--ka-survival-out of the index")
    parser.add_argument("--ksize", type=int, required=True)
    args = parser.parse_args()
    csv.field_size_limit(sys.maxsize)
    with open(args.fit, newline="") as f:
        fit = next(csv.DictReader(f), None)
    if fit is None:
        parser.error(f"{args.fit} has no rows")
    if float(fit["r_database"]) != 1.0:
        parser.error(f"{args.fit} is a fitted line, not the closed form")
    with open(args.hits, newline="") as f:
        scores = best_scores(csv.DictReader(f)).values()
    lengths = [len(s) for _, s in read_fasta(args.queries)]
    k, lam, n = (
        float(fit[c]) for c in ("k", "lambda_analytic", "database_residues")
    )
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(("raw_score", "pairs", "expected", "ratio"))
    for s, pairs, expected, ratio in control(scores, lengths, k, lam, n, args.ksize):
        writer.writerow((s, pairs, f"{expected:.2f}", f"{ratio:.4f}"))


if __name__ == "__main__":
    main()
