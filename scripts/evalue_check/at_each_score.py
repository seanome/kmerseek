"""Pairs found over expected, judged at the scores a region can have.

usage: at_each_score.py COMBINED_DIR QUERIES_DIR SETTING [SETTING ...] > at_each_score.tsv

One more matching residue divides a region's E-value by e^s, so no region has an E-value between
two scores. If E-values are right, n queries have n e (1 - e^-s) pairs at exactly E-value e. A pair
found there therefore counts s / (e (1 - e^-s)), and over a range of ln E that is W wide the counts
add up to n W. The reading is the sum over n W: 1 means the E-values are right at each score,
above 1 means they are too low. s is r_database x lambda, with r_database from the log and lambda
from the region's own match probability u, region_pr_same: u e^lambda + (1 - u) e^(-2 lambda) = 1.
(The log rounds K to four decimals, which is 0.0000 for some fits, so K is not used.) Both ranges, one above E = 1 and one below, are a whole
number of database steps wide, and at least a factor of 10.

A setting whose K could not be fitted is left out, since every row then has that other E-value.
A row whose E-value comes from its run of matches (region_evalue_source run_step) has
s = -ln(region_pr_same). Its share of the pairs counted is in the last column.
"""

import csv
import gzip
import math
import re
import sys
from functools import lru_cache
from pathlib import Path

from found_over_expected import GROUPS, length_group, own_pairs
from make_queries import read_fasta
from step_average import SETS, step_of

ALL_SETS = {**SETS, "shuffled E. coli": ("ecoli.sub8.shuffled", "ecoli")}
RANGES = ("above 1", "below 1")
MISMATCH_PENALTY = 2
COLUMNS = ("setting", "query_kind", "range", "from_evalue", "to_evalue", "group", "queries",
           "pairs", "reading", "standard_error", "run_step_share")  # fmt: skip


@lru_cache(maxsize=None)
def lambda_of(u):
    """The positive root of u e^x + (1 - u) e^(-2x) = 1, by bisection."""
    low, high = 1e-6, -math.log(u)
    for _ in range(50):
        middle = (low + high) / 2
        if u * math.exp(middle) + (1 - u) * math.exp(-MISMATCH_PENALTY * middle) < 1:
            low = middle
        else:
            high = middle
    return (low + high) / 2


def region_step(row, r_database):
    """ln of how many times lower the E-value gets with one more match."""
    u = float(row["region_pr_same"])
    if row["region_evalue_source"] == "run_step":
        return -math.log(u)
    return r_database * lambda_of(u)


def best_regions(rows, r_database, highest):
    """(query, target) to (E-value, step, from a run) of the pair's lowest E-value."""
    best = {}
    for row in rows:
        evalue = float(row["region_evalue"] or "inf")
        pair = row["query_name"], row["target_name"]
        if evalue <= highest and evalue < best.get(pair, (float("inf"),))[0]:
            step = region_step(row, r_database)
            best[pair] = evalue, step, row["region_evalue_source"] == "run_step"
    return best


def width(step):
    """Whole number of steps, at least ln 10."""
    return step * math.ceil(math.log(10) / step - 1e-9)


def reading(regions, n_queries, low, high):
    """(pairs, reading, standard error) of the regions with low < E-value <= high."""
    weights = [s / (e * -math.expm1(-s)) for e, s, *_ in regions if low < e <= high]
    total = n_queries * math.log(high / low)
    return len(weights), sum(weights) / total, math.sqrt(sum(w * w for w in weights)) / total


def has_no_fit(log):
    """Whether a search log says K could not be fitted, during the search or in the index."""
    return "Karlin-Altschul: no fit" in log or "holds no Karlin-Altschul fit" in log


def rows_of(base, queries, left_out):
    log = Path(f"{base}.log").read_text()
    r_database = float(re.search(r"r_database ([\d.]+)", log).group(1))
    wide = width(step_of(log))
    csv.field_size_limit(sys.maxsize)
    with gzip.open(f"{base}.hits.csv.gz", "rt", newline="") as handle:
        best = best_regions(csv.DictReader(handle), r_database, math.exp(wide))
    group_of = {name: length_group(len(sequence)) for name, sequence in queries}
    for name, (low, high) in zip(RANGES, ((1, math.exp(wide)), (math.exp(-wide), 1))):
        for group in GROUPS:
            inside = [r for p, r in best.items()
                      if p not in left_out and group in ("pooled", group_of[p[0]])]  # fmt: skip
            n = sum(group in ("pooled", g) for g in group_of.values())
            pairs, value, error = reading(inside, n, low, high)
            runs = sum(r[2] for r in inside if low < r[0] <= high) / max(pairs, 1)
            yield (name, f"{low:.4f}", f"{high:.4f}", group, n, pairs, f"{value:.4f}",
                   f"{error:.4f}", f"{runs:.3f}")  # fmt: skip


def main(combined_dir, queries_dir, *settings):
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(COLUMNS)
    fasta = {
        name: read_fasta(Path(queries_dir) / f"{name}.fasta")
        for name in {"ecoli", "ecoli.sub8", *(q for q, _ in ALL_SETS.values())}
    }
    own = own_pairs(fasta["ecoli.sub8.shuffled"], fasta["ecoli.sub8"], fasta["ecoli"])
    for setting in settings:
        logs = (Path(combined_dir) / setting).glob("*.on.*.log")
        if any(has_no_fit(log.read_text()) for log in logs):
            print(f"left out, K could not be fitted: {setting}", file=sys.stderr)
            continue
        for kind, (queries, database) in ALL_SETS.items():
            base = Path(combined_dir) / setting / f"{queries}.on.{database}"
            left_out = own if kind == "shuffled E. coli" else frozenset()
            for row in rows_of(base, fasta[queries], left_out):
                out.writerow((setting, kind, *row))


if __name__ == "__main__":
    main(*sys.argv[1:])
