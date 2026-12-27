#!/usr/bin/env python3
"""found_over_expected.py with the whole-number correction on Karlin-Altschul E-values.

    python whole_number_correction.py --hits HITS.csv --queries Q.fasta [its other options]

kmerseek does not apply this correction to them. A raw score is a whole number, so an E-value jumps
by e^lambda from one score to the next and a cutoff falls somewhere between two of them. Averaged
over where it falls, fewer chance pairs pass than the E-value says, by (1 - e^-lambda) / lambda.
Here each region_ka_evalue is multiplied by that factor at the region's own lambda. Exact-run
E-values are left as they are: kmerseek corrects those itself. docs/validation/closed_form_k/
table5_whole_number_correction.tsv holds the readings both ways.
"""

import math

import found_over_expected


def region_lambda(u):
    """The root of u e^l + (1 - u) e^(-2 l) = 1 at mismatch penalty 2; None from u = 2/3 up."""
    if u >= 2 / 3:
        return None
    # The left side falls from 1 at l = 0 to its minimum here, and then rises through 1.
    low, high = max(math.log(2 * (1 - u) / u) / 3, 1e-9), 1 - math.log(u)
    for _ in range(80):
        middle = (low + high) / 2
        above = u * math.exp(middle) + (1 - u) * math.exp(-2 * middle) > 1
        low, high = (low, middle) if above else (middle, high)
    return (low + high) / 2


def corrected(row):
    lam = region_lambda(float(row["region_pr_same"]))
    if row["region_evalue_source"] == "ka" and lam:
        row["region_evalue"] = float(row["region_evalue"]) * -math.expm1(-lam) / lam
    return row


def main():
    plain = found_over_expected.lowest_evalues
    found_over_expected.lowest_evalues = lambda rows: plain(map(corrected, rows))
    found_over_expected.main()


if __name__ == "__main__":
    main()
