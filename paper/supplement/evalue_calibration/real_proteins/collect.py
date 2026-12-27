#!/usr/bin/env python3
"""Join the counts of run.sbatch into one table and apply the rule of README.md.

    python collect.py COUNTS_FOLDER      # writes found_over_expected.csv, not_measured.csv, verdict.md
"""

import csv
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEARCHES = {
    "yeast.sub8.on.ecoli": ("real yeast", "E. coli"),
    "ecoli.sub8.on.yeast": ("real E. coli", "yeast"),
    "yeast.sub8.reversed.on.ecoli": ("reversed yeast", "E. coli"),
    "ecoli.sub8.reversed.on.yeast": ("reversed E. coli", "yeast"),
    "yeast_shuffled.sub8.on.ecoli": ("shuffled yeast", "E. coli"),
}
DECIDING = (("real yeast", "E. coli"), ("real E. coli", "yeast"))
SHOWN_ONLY = ("gbmr4", "protein20")
LOW, HIGH = 0.8, 1.25


def read_counts(folder, settings):
    rows, missing = [], []
    for alphabet, k, fit in settings:
        here = Path(folder) / f"{fit}.{alphabet}"
        for name, (queries, database) in SEARCHES.items():
            path = here / f"{name}.tsv"
            if not (here / "done").exists() or not path.exists():
                missing.append((alphabet, k, fit, queries, database))
                continue
            with open(path, newline="") as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    found, expected = int(r["pairs"]), float(r["expected"])
                    half = 1.96 * math.sqrt(found)
                    ratio = [f"{v / expected:.4f}" if expected else ""
                             for v in (found, max(found - half, 0), found + half)]
                    rows.append(dict(zip(COLUMNS, (
                        alphabet, k, fit, queries, database, r["class"], r["cutoff"], r["group"],
                        r["queries"], found, r["expected"], *ratio))))
    return rows, missing


COLUMNS = ("alphabet,k,fit,queries,database,pairs_counted,cutoff,query_length_group,n_queries,"
           "pairs_found,pairs_expected,found_over_expected,low95,high95").split(",")


def verdict(rows, alphabets):
    """Text of verdict.md and whether the shuffled fit holds."""
    def get(fit, search, cutoff, column):
        return {r["alphabet"]: float(r[column]) for r in rows
                if (r["queries"], r["database"]) == search and r["fit"] == fit
                and r["pairs_counted"] == "unannotated" and float(r["cutoff"]) == cutoff
                and r["query_length_group"] == "pooled" and r["alphabet"] in alphabets}
    lines, holds = [], True
    for search in DECIDING:
        inside = {}
        for fit in ("default", "shuffled"):
            at10 = get(fit, search, 10, "found_over_expected")
            inside[fit] = sorted(a for a, v in at10.items() if LOW <= v <= HIGH)
        above = sorted(a for a, v in get("shuffled", search, 1, "low95").items() if v > HIGH)
        above_default = sorted(a for a, v in get("default", search, 1, "low95").items() if v > HIGH)
        passed = (len(inside["shuffled"]) >= 8,
                  len(inside["shuffled"]) > len(inside["default"]), len(above) <= 3)
        holds &= all(passed)
        lines += [f"## {search[0]} proteins on {search[1]}", "",
                  "| Rule | Shuffled fit | Default fit | Met |", "|---|---|---|---|",
                  f"| 1. in range at E <= 10, at least 8 of {len(alphabets)} | "
                  f"{len(inside['shuffled'])} | {len(inside['default'])} | {'yes' if passed[0] else 'no'} |",
                  f"| 2. more than the default | {len(inside['shuffled'])} | {len(inside['default'])} | "
                  f"{'yes' if passed[1] else 'no'} |",
                  f"| 3. clearly above 1.25 at E <= 1, at most 3 | {len(above)} | {len(above_default)} | "
                  f"{'yes' if passed[2] else 'no'} |", "",
                  f"Shuffled fit, in range: {', '.join(inside['shuffled']) or 'none'}.",
                  f"Default fit, in range: {', '.join(inside['default']) or 'none'}.",
                  f"Shuffled fit, above 1.25 at E <= 1: {', '.join(above) or 'none'}.", ""]
    head = ["# The shuffled fit " + ("holds" if holds else "does not hold") + " by the rule of README.md", "",
            "Pairs of real proteins with no shared annotation.", ""]
    return "\n".join(head + lines), holds


def write(path, columns, rows):
    with open(path, "w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(columns)
        out.writerows(rows)


def main():
    with open(HERE / "settings.tsv", newline="") as f:
        settings = [tuple(r[:3]) for r in csv.reader(f, delimiter="\t")]
    rows, missing = read_counts(sys.argv[1], settings)
    write(HERE / "found_over_expected.csv", COLUMNS, [[r[c] for c in COLUMNS] for r in rows])
    write(HERE / "not_measured.csv", ("alphabet", "k", "fit", "queries", "database"), missing)
    alphabets = sorted({a for a, _, _ in settings} - set(SHOWN_ONLY))
    text, _ = verdict(rows, alphabets)
    (HERE / "verdict.md").write_text(text)
    print(len(rows), "rows;", len(missing), "searches not measured\n")
    print(text)


if __name__ == "__main__":
    main()
