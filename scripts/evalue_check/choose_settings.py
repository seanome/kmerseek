"""Rank the settings of each alphabet by how right their E-values are at each score.

usage: choose_settings.py at_each_score_ecoli.tsv > chosen_settings_ecoli.tsv

A setting has 40 readings: four chance query sets, two ranges of E-value, and all queries together
or one of four length groups. It passes when none is above 1.25. Its distance from 1 is the mean of
|ln reading| over the eight readings of all queries together. The first setting of an alphabet is
the passing one with the smallest distance or, when none passes, the one with the fewest readings
above 1.25 (then the smallest distance). The last column counts readings whose value less two
standard errors is still above 1.25.
"""

import csv
import math
import sys
from collections import defaultdict

from alphabet_order import in_order

LIMIT = 1.25
COLUMNS = ("alphabet", "rank", "lambda_rule", "k_from", "mask", "passes", "distance", "lowest",
           "highest", "highest_in_a_length_group", "above_limit", "surely_above_limit")  # fmt: skip


def summary(rows):
    """(readings above the limit, distance, lowest, highest, highest of all, surely above)."""
    values = [float(r["reading"]) for r in rows]
    pooled = [float(r["reading"]) for r in rows if r["group"] == "pooled"]
    distance = sum(abs(math.log(max(v, 0.01))) for v in pooled) / len(pooled)
    sure = sum(float(r["reading"]) - 2 * float(r["standard_error"]) > LIMIT for r in rows)
    above = sum(v > LIMIT for v in values)
    return above, distance, min(pooled), max(pooled), max(values), sure


def ranked(rows):
    """alphabet to its [(setting, summary)], best first; alphabets as in alphabet_order.py."""
    by_setting = defaultdict(list)
    for row in rows:
        by_setting[row["setting"]].append(row)
    out = defaultdict(list)
    for setting, group in by_setting.items():
        out[setting.split(".")[0]].append((setting, summary(group)))
    return {a: sorted(s, key=lambda pair: pair[1][:2]) for a, s in ((a, out[a]) for a in in_order(out))}


def main(path):
    with open(path) as handle:
        alphabets = ranked(csv.DictReader(handle, delimiter="\t"))
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(COLUMNS)
    for alphabet, settings in alphabets.items():
        for rank, (setting, (above, distance, low, high, group, sure)) in enumerate(settings, 1):
            numbers = (f"{v:.3f}" for v in (distance, low, high, group))
            passes = "yes" if above == 0 else "no"
            out.writerow((alphabet, rank, *setting.split(".")[1:], passes, *numbers, above, sure))


if __name__ == "__main__":
    main(*sys.argv[1:])
