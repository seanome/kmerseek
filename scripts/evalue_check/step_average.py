"""Found over expected averaged over one whole step between neighbouring scores.

usage: step_average.py COMBINED_DIR QUERIES_DIR SETTING [SETTING ...] > step_average_ecoli.tsv

One more matching residue divides an E-value by e^s, with s = lambda x r_database. No pair can
have an E-value between two scores, so correct E-values read anywhere from e^-s to 1 at a single
cutoff. Averaged over cutoffs spread evenly in ln E over one step, they read (1 - e^-s) / s
whatever the cutoffs are. This averages over cutoffs from e^-s to 1 and divides by that number:
1 means the E-values are right. lambda is the one at the database's own match probability, so the
size of the step is an estimate for rules that give each region its own lambda.
"""

import csv
import gzip
import math
import re
import sys
from pathlib import Path

from found_over_expected import lowest_evalues

SETS = {
    "random on random": ("ecoli.sub8.random", "ecoli.random_db"),
    "shuffled yeast": ("yeast.sub8.shuffled", "ecoli"),
    "reversed yeast": ("yeast.sub8.reversed", "ecoli"),
}
N_CUTOFFS = 200


def step_reading(evalues, n_queries, step):
    """(average reading, what correct E-values read, pairs at E <= 1) over one step below 1."""
    cutoffs = [math.exp(-step * (i + 0.5) / N_CUTOFFS) for i in range(N_CUTOFFS)]
    readings = [sum(e <= c for e in evalues) / (c * n_queries) for c in cutoffs]
    correct = (1 - math.exp(-step)) / step
    return sum(readings) / N_CUTOFFS, correct, sum(e <= 1 for e in evalues)


def step_of(log):
    """lambda x r_database, from a kmerseek search log."""
    r_database = float(re.search(r"r_database ([\d.]+)", log).group(1))
    lam = re.search(r"closed-form lambda ([\d.]+)|; closed form ([\d.]+) at", log)
    return float(lam.group(1) or lam.group(2)) * r_database


def main(combined_dir, queries_dir, *settings):
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(("setting", "query_kind", "step", "pairs", "average", "correct", "ratio"))
    for setting in settings:
        for kind, (queries, database) in SETS.items():
            base = Path(combined_dir) / setting / f"{queries}.on.{database}"
            with open(Path(queries_dir) / f"{queries}.fasta") as handle:
                n_queries = sum(line.startswith(">") for line in handle)
            with gzip.open(f"{base}.hits.csv.gz", "rt") as handle:
                evalues = [e for e in lowest_evalues(csv.DictReader(handle)).values() if e <= 1]
            step = step_of(Path(f"{base}.log").read_text())
            average, correct, pairs = step_reading(evalues, n_queries, step)
            row = (f"{step:.3f}", pairs, f"{average:.3f}", f"{correct:.3f}")
            out.writerow((setting, kind, *row, f"{average / correct:.3f}"))


if __name__ == "__main__":
    main(*sys.argv[1:])
