#!/usr/bin/env python3
"""Known-answer control for the closed-form K: random queries against a random database.

    python closed_form_control.py --hits OUT.csv --queries Q.fasta --targets DB.fasta \\
        --fit DB.fit.csv --ksize 5

For a raw score s, the pairs whose best region scores at least s, over the pairs the closed form
promises. It promises E = K q t e^(-lambda_database s) regions between a query of q residues and a
target of t, so the pair has at least one with probability 1 - e^(-E), and these are summed over
all pairs. Dividing by the regions promised instead would read below 1 with a correct K wherever a
pair has several chance regions: gbmr4 at k = 10 has 6 per pair. Raw score = matches minus 2 x
mismatches. Printed for s0, s0 + 1 and s0 + 2, where s0 = ksize + 1. The count starts one
above the score of a bare seed, an exact run of ksize positions.
The hits must come from a search with --max-evalue inf and --min-shared-kmers 1: with the default
2, a run of ksize followed by a mismatch and more matches would be dropped, though it can score
above s0. Exit status 3 says that fewer than 30 pairs reach s0, so there is no control.
"""

import argparse
import csv
import math
import sys
from collections import Counter

from make_queries import read_fasta

MISMATCH_PENALTY = 2
MIN_PAIRS = 30
TOO_FEW_PAIRS = 3  # exit status


class TooFewPairs(ValueError):
    pass


def best_scores(rows):
    """(query, target) to the highest raw score among the pair's regions."""
    best = {}
    for row in rows:
        mismatches = int(row["region_n_mismatches"])
        score = int(row["region_length"]) - (1 + MISMATCH_PENALTY) * mismatches
        pair = row["query_name"], row["target_name"]
        best[pair] = max(score, best.get(pair, score))
    return best


def expected_pairs(query_lengths, target_lengths, regions_per_cell):
    """Pairs with at least one region, at `regions_per_cell` regions per query x target residue."""
    targets = Counter(target_lengths)
    return sum(
        n_q * n_t * -math.expm1(-regions_per_cell * q * t)
        for q, n_q in Counter(query_lengths).items()
        for t, n_t in targets.items()
    )


def control(scores, query_lengths, target_lengths, ka_k, lam, ksize):
    """[(s, pairs, expected, ratio)] at s0, s0 + 1 and s0 + 2; `ka_k` is Karlin-Altschul K."""
    def at_least(s):
        return sum(score >= s for score in scores)

    start = ksize + 1
    if at_least(start) < MIN_PAIRS:
        raise TooFewPairs(f"fewer than {MIN_PAIRS} pairs score above ksize = {ksize}")
    out = []
    for s in range(start, start + 3):
        expected = expected_pairs(query_lengths, target_lengths, ka_k * math.exp(-lam * s))
        out.append((s, at_least(s), expected, at_least(s) / expected))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--hits", required=True)
    parser.add_argument("--queries", required=True)
    parser.add_argument("--targets", required=True, help="FASTA the index was built from")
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
    queries, targets = ([len(s) for _, s in read_fasta(p)] for p in (args.queries, args.targets))
    if sum(targets) != int(fit["database_residues"]):
        parser.error(f"{args.targets} is not the database of {args.fit}")
    try:
        table = control(
            scores, queries, targets, float(fit["k"]), float(fit["lambda_analytic"]), args.ksize
        )
    except TooFewPairs as error:
        print(error, file=sys.stderr)
        sys.exit(TOO_FEW_PAIRS)
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(("raw_score", "pairs", "expected", "ratio"))
    for s, pairs, expected, ratio in table:
        writer.writerow((s, pairs, f"{expected:.2f}", f"{ratio:.4f}"))


if __name__ == "__main__":
    main()
