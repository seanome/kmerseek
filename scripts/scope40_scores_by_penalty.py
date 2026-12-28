#!/usr/bin/env python3
"""Collect the SCOPe40 same-family score of every kmerseek search by mismatch penalty.

Reads three tables of seanome/2024-kmerseek-analysis (pull request 229) and joins each
search to the penalty it used. protein20 comes from kmerseek 0.5.1 and every other alphabet
from 0.5.0, because 0.5.0 did not extend protein20 regions. Extended searches on an index
with no Karlin-Altschul fit are left out (625 of 1,396): they were ranked by another E-value.

    python scripts/scope40_scores_by_penalty.py ANALYSIS_CHECKOUT > scores.tmp && mv scores.tmp docs/bit_scores/scope40_scores.tsv

ANALYSIS_CHECKOUT is a checkout of commit 6cb67eb7b8f61d666a115623e8c3de6ed7ebc648.
"""

import csv
import sys
from pathlib import Path

NO_FIT = "no fit, ranked by run E-value"


def read(path):
    """The rows of a tab-separated table, without its comment lines."""
    with open(path) as handle:
        lines = (line for line in handle if not line.startswith("#"))
        return list(csv.DictReader(lines, delimiter="\t"))


def main(checkout):
    settings = (
        "nextflow-runs/scope40-alphabet-ksize-v040/assets/settings_per_alphabet.tsv"
    )
    penalties = {row["alphabet"]: row for row in read(checkout / settings)}
    sources = [
        (
            "scope40_v050_vs_v040_per_search.tsv",
            "v050",
            lambda name: name != "protein20",
        ),
        (
            "scope40_protein20_v040_v050_v051.tsv",
            "v051",
            lambda name: name == "protein20",
        ),
    ]
    rows = []
    for table, version, has_alphabet in sources:
        for row in read(checkout / "tables" / table):
            extended = row["setting"] != "exact"
            if (
                row["level"] != "family"
                or not extended
                or not has_alphabet(row["alphabet"])
                or row[f"fit_{version}"] == NO_FIT
            ):
                continue
            penalty = penalties[row["alphabet"]][row["setting"]]
            score = row[f"auc_{version}"]
            release = f"0.{version[2]}.{version[3]}"
            rows.append([row["alphabet"], row["ksize"], penalty, score, release])
    # Written last, so that a missing source leaves no table that looks complete.
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(["alphabet", "ksize", "penalty", "score", "kmerseek"])
    out.writerows(rows)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: scope40_scores_by_penalty.py ANALYSIS_CHECKOUT")
    main(Path(sys.argv[1]))
