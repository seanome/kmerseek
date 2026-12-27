"""Which settings pass when 95% of their readings must be at most 1.25, with either fit.

usage: pass_95_percent.py COMPARE.tsv [COMPARE.tsv ...] > pass_95_percent_ecoli.tsv

Olga set this limit on 2026-12-27, after the results of compare_fit_from.py were read, so it is
not the rule of decision_rule.md. A setting has 40 readings and passes with at most 2 above 1.25.
One row is one alphabet, k-mer size and fit. The first setting is the passing one with the
smallest distance from 1, empty when none passes.
"""

import csv
import sys

from alphabet_order import rank

ALLOWED = 2  # 5% of 40 readings
FITS = (("every-score", "before"), ("seed", "after"))


def passes(row, side):
    """False too when the setting has no fit, so no readings."""
    above = row[f"above_limit_{side}"]
    return above != "" and int(above) <= ALLOWED


def table(rows):
    pairs = {}
    for row in rows:
        pairs.setdefault((row["alphabet"], int(row["ksize"])), []).append(row)
    for (alphabet, ksize), group in sorted(pairs.items(), key=lambda p: (rank(p[0][0]), p[0][1])):
        for fit, side in FITS:
            good = [r for r in group if passes(r, side)]
            best = min(good, key=lambda r: float(r[f"distance_{side}"]), default=None)
            first = (best["lambda_rule"], best["mask"], best[f"above_limit_{side}"],
                     best[f"distance_{side}"]) if best else ("",) * 4  # fmt: skip
            yield (alphabet, ksize, fit, len(group), len(good), *first)


def main(*paths):
    rows = []
    for path in paths:
        with open(path) as handle:
            rows += csv.DictReader(handle, delimiter="\t")
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(("alphabet", "ksize", "ka_fit_from", "settings", "settings_passing",
                  "first_lambda_rule", "first_mask", "first_above_limit", "first_distance"))  # fmt: skip
    out.writerows(table(rows))


if __name__ == "__main__":
    main(*sys.argv[1:])
