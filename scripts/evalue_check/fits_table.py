"""The fit each search used, on both sides, read from the search logs.

usage: fits_table.py BEFORE_DIR AFTER_DIR [BEFORE_DIR AFTER_DIR ...] > fits.tsv

Each folder holds one folder per setting, as run_checks.sbatch writes it. The logs are read, not
DB.fit.csv, because a masked search fits again with its own give-up margin. fit_x is the range of
x = lambda S the line was read from. Both are empty where that side has no fit. seed_x is the
lower edge of the bin that holds the score of the seed, one full matching k-mer.
"""

import csv
import math
import re
import sys
from pathlib import Path

from alphabet_order import rank

BIN_WIDTH = 0.5
QUERIES = {"ecoli": "ecoli.sub8.shuffled", "ecoli.random_db": "ecoli.sub8.random",
           "yeast": "ecoli.sub8.shuffled", "yeast.random_db": "ecoli.sub8.random"}  # fmt: skip
FIT = re.compile(r"Karlin-Altschul: K .*?r_database ([\d.]+).*?fit on x ([\d.]+\.\.[\d.]+)")


def read_fit(run, db):
    """[r_database, x range] of the search on `db`; empty when K could not be fitted."""
    found = FIT.search((run / f"{QUERIES[db]}.on.{db}.log").read_text())
    return list(found.groups()) if found else ["", ""]


def seed_x(runs, db, ksize):
    for run in runs:
        if (curve := run / f"{db}.fit.csv").exists():
            with open(curve) as handle:
                lam = float(next(csv.DictReader(handle))["lambda_analytic"])
            return BIN_WIDTH * math.floor(ksize * lam / BIN_WIDTH)
    return ""


def main(*folders):
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(("alphabet", "ksize", "lambda_rule", "mask", "database", "seed_x",
                  "r_database_before", "fit_x_before", "r_database_after", "fit_x_after"))  # fmt: skip
    table = []
    for before, after in zip(*[iter(map(Path, folders))] * 2, strict=True):
        for run in sorted(after.iterdir()):
            lines = (run / "settings.txt").read_text().splitlines()
            settings = dict(line.split("=", 1) for line in lines)
            ksize = int(settings["KSIZE"])
            alphabet, rule, _, mask = run.name.split(".")
            for db in settings["DATABASES"].split():
                runs = before / run.name, after / run.name
                table.append((alphabet, ksize, rule, mask, db, seed_x(runs, db, ksize),
                              *read_fit(runs[0], db), *read_fit(runs[1], db)))  # fmt: skip
    out.writerows(sorted(table, key=lambda r: (rank(r[0]), *r[1:5])))


if __name__ == "__main__":
    main(*sys.argv[1:])
