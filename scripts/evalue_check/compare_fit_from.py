"""Compare settings scored with and without --ka-fit-from seed.

The seed is one full matching k-mer.

usage: compare_fit_from.py KSIZE BEFORE.tsv AFTER.tsv [KSIZE BEFORE.tsv AFTER.tsv ...]

BEFORE and AFTER are tables of at_each_score.py. A setting scored in only one of the two, such
as one whose K could not be fitted, is printed with an empty side. The columns are those of
choose_settings.py: readings above 1.25 of 40, distance from 1 over the eight readings of all
queries together, the lowest and highest of those eight, and the highest of all 40. For tables of
at_each_score_yeast.py set READINGS=30: six readings are then of all queries together.
"""

import csv
import os
import sys
from collections import defaultdict

from alphabet_order import rank
from choose_settings import summary

SIDE = ("above_limit", "distance", "lowest", "highest", "highest_in_a_length_group", "surely_above")
# Four query sets on E. coli. at_each_score_yeast.py has three, so 30.
READINGS = int(os.environ.get("READINGS", 40))


def by_setting(path):
    """setting to its summary; every setting must have all 40 readings."""
    rows = defaultdict(list)
    with open(path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            rows[row["setting"]].append(row)
    short = {s: len(r) for s, r in rows.items() if len(r) != READINGS}
    if short:
        raise SystemExit(f"{path}: not {READINGS} readings: {short}")
    return {s: summary(r) for s, r in rows.items()}


def verdict(before, after):
    """Whether the fit from the seed is better: fewer readings above the limit, then a smaller distance."""
    if before is None or after is None:
        return "one side has no fit"
    if before == after:
        return "same"
    return "better" if after[:2] < before[:2] else "worse"


def cells(side):
    return [""] * len(SIDE) if side is None else [
        side[0], *(f"{v:.3f}" for v in side[1:5]), side[5]]  # fmt: skip


def main(*args):
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    names = [f"{c}_{side}" for side in ("before", "after") for c in SIDE]
    out.writerow(("alphabet", "ksize", "lambda_rule", "mask", "seed_is", *names))
    table = []
    for ksize, before_path, after_path in zip(*[iter(args)] * 3, strict=True):
        before, after = by_setting(before_path), by_setting(after_path)
        # Only settings that were run with the option; BEFORE may hold closed forms and more.
        alphabets = {s.split(".")[0] for s in after}
        for setting in sorted(set(before) | set(after)):
            alphabet, rule, k_from, mask = setting.split(".")
            if alphabet not in alphabets or k_from != "fitted":
                continue
            b, a = before.get(setting), after.get(setting)
            table.append((alphabet, ksize, rule, mask, verdict(b, a), *cells(b), *cells(a)))
    out.writerows(sorted(table, key=lambda r: (rank(r[0]), int(r[1]), r[2:4])))


if __name__ == "__main__":
    main(*sys.argv[1:])
