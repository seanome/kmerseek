"""Number the proteins of a FASTA file, and count another tool's chance pairs like kmerseek's.

    other_tools.py number IN.fasta OUT.fasta
    other_tools.py count SETTING KIND HITS.tsv QUERIES.fasta DATABASE.fasta [SOURCES.fasta]

HITS.tsv has the query's number, the target's number and the E-value. `count` prints one row for
each query-length group: pairs found over expected at E <= 10, 1 and 0.1, and the reading of
at_each_score.py above and below E = 1. MMseqs2 and DIAMOND score with BLOSUM62, gap open 11 and
extend 1: one more point of score divides the E-value by e^0.267. SOURCES are the real proteins
that shuffled E. coli queries were made from; the pairs with their own source are left out.
"""

import csv
import math
import sys

from at_each_score import reading, width
from found_over_expected import CUTOFFS, GROUPS, length_group, own_pairs
from make_queries import read_fasta

STEP = 0.267
COLUMNS = ("setting", "query_kind", "group", "queries", "pairs_at_1",
           *(f"found_over_expected_at_{c:g}" for c in CUTOFFS),
           "reading_above_1", "error_above_1", "reading_below_1", "error_below_1")  # fmt: skip


def number(source, out):
    with open(out, "w") as handle:
        for i, (_, sequence) in enumerate(read_fasta(source)):
            handle.write(f">{i}\n{sequence}\n")


def lowest_evalues(path, queries, database):
    """(query, target) to the pair's lowest E-value."""
    lowest = {}
    with open(path) as handle:
        for q, t, evalue in csv.reader(handle, delimiter="\t"):
            pair = queries[int(q)][0], database[int(t)][0]
            lowest[pair] = min(float(evalue), lowest.get(pair, math.inf))
    return lowest


def rows(lowest, queries):
    group_of = {name: length_group(len(sequence)) for name, sequence in queries}
    top = math.exp(width(STEP))
    for group in GROUPS:
        n = sum(group in ("pooled", g) for g in group_of.values())
        evalues = [e for (q, _), e in lowest.items() if group in ("pooled", group_of[q])]
        ratios = [sum(e <= c for e in evalues) / (c * n) for c in CUTOFFS]
        # A pair at E = 0 has no weight that can be computed; there is none among chance pairs.
        regions = [(e, STEP) for e in evalues]
        above, below = (reading(regions, n, *r)[1:] for r in ((1, top), (1 / top, 1)))
        yield group, n, sum(e <= 1 for e in evalues), *ratios, *above, *below


def count(setting, kind, hits, queries_path, database_path, sources_path=None):
    queries, database = read_fasta(queries_path), read_fasta(database_path)
    lowest = lowest_evalues(hits, queries, database)
    if sources_path:
        for pair in own_pairs(queries, read_fasta(sources_path), database):
            lowest.pop(pair, None)
    for group, n, pairs, *values in rows(lowest, queries):
        print(setting, kind, group, n, pairs, *(f"{v:.4f}" for v in values), sep="\t")


if __name__ == "__main__":
    if sys.argv[1] == "header":
        print(*COLUMNS, sep="\t")
    else:
        {"number": number, "count": count}[sys.argv[1]](*sys.argv[2:])
