#!/usr/bin/env python3
"""Put the counts of run_checks.sbatch side by side for two counts of places (--ka-area).

    python area_tables.py [--before DIR] --after DIR --out DIR \
        --alphabets hp_lehninger2 protein20 --chosen residues score-length

--before holds ALPHABET/, --after holds ALPHABET.AREA.DATABASE/ (one run_checks.sbatch folder
each). Writes before_after.csv, options.csv, fits.csv and region_lengths.csv into --out. The last
leaves out score bins that hold no region.
"""

import argparse
import csv
from fractions import Fraction
from pathlib import Path

AREAS = ("residues", "score-length")
KINDS = {
    "ecoli": (
        ("shuffled E. coli", "ecoli.sub8.shuffled.on.ecoli.tsv", "all"),
        ("shuffled yeast", "yeast.sub8.shuffled.on.ecoli.tsv", "all"),
        ("random on random", "ecoli.sub8.random.on.ecoli.random_db.tsv", "all"),
        ("reversed yeast", "yeast.sub8.reversed.on.ecoli.tsv", "all"),
        ("real unannotated", "yeast.sub8.on.ecoli.classes.tsv", "unannotated"),
    ),
    "yeast": (
        ("shuffled E. coli", "ecoli.sub8.shuffled.on.yeast.tsv", "all"),
        ("random on random", "ecoli.sub8.random.on.yeast.random_db.tsv", "all"),
        ("reversed E. coli", "ecoli.sub8.reversed.on.yeast.tsv", "all"),
        ("real unannotated", "ecoli.sub8.on.yeast.classes.tsv", "unannotated"),
    ),
}


def closer(before, after):
    """Whether `after` is nearer to 1 than `before`; read as decimals, so ties are ties."""
    was, now = (abs(Fraction(x) - 1) for x in (before, after))
    return "same" if was == now else "yes" if now < was else "no"


def counts(path, kind):
    """(cutoff, group) to the row of a found_over_expected.py table."""
    with open(path, newline="") as f:
        rows = [r for r in csv.DictReader(f, delimiter="\t") if r["class"] == kind]
    return {(r["cutoff"], r["group"]): r for r in rows}


def folder(after, alphabet, area, file):
    """The run_checks.sbatch folder of `after` whose database `file` was searched against."""
    database = file.split(".on.")[1].removesuffix(".tsv").removesuffix(".classes")
    return after / f"{alphabet}.{area}.{database}"


def before_after(args, alphabet):
    for database in args.databases:
        for kind, file, label in KINDS[database]:
            old = counts(args.before / alphabet / file, label)
            area = args.chosen[alphabet]
            new = counts(folder(args.after, alphabet, area, file) / file, label)
            for key, was in old.items():
                now = new[key]
                ratios = was["found_over_expected"], now["found_over_expected"]
                yield (
                    alphabet, database, kind, *key, was["queries"], was["pairs"], ratios[0],
                    now["pairs"], ratios[1], closer(*ratios),
                )  # fmt: skip


def options(args, alphabet):
    for area in AREAS:
        for database in args.databases:
            for kind, file, label in KINDS[database]:
                rows = counts(folder(args.after, alphabet, area, file) / file, label)
                for key, row in rows.items():
                    chosen = "yes" if area == args.chosen[alphabet] else "no"
                    ratio = row["found_over_expected"]
                    yield alphabet, area, database, kind, *key, ratio, chosen


def fit_rows(args, alphabet, area):
    """(database, rows of its fit CSV) for the real and the random databases."""
    for database in (d + end for d in args.databases for end in ("", ".random_db")):
        path = args.after / f"{alphabet}.{area}.{database}" / f"{database}.fit.csv"
        with open(path, newline="") as f:
            yield database, list(csv.DictReader(f))


def fits(args, alphabet):
    for area in AREAS:
        for database, rows in fit_rows(args, alphabet, area):
            yield alphabet, database, rows[0]["ka_area"], rows[0]["k"], rows[0]["r_database"]


def region_lengths(args, alphabet):
    for database, rows in fit_rows(args, alphabet, "score-length"):
        at_least = [int(r["n_regions_at_least"]) for r in rows] + [0]
        for r, here, above in zip(rows, at_least, at_least[1:]):
            if here > above and r["mean_region_length"]:
                yield (
                    alphabet, database, round(float(r["x"]) / float(r["bin_width"])), r["x"],
                    here - above, r["mean_region_length"], r["mean_region_length_from"],
                )  # fmt: skip


TABLES = {
    "before_after": (
        before_after,
        "setting,database,query_kind,cutoff,group,queries,pairs_before,"
        "found_over_expected_before,pairs_after,found_over_expected_after,closer_to_1",
    ),
    "options": (
        options,
        "alphabet,option,database,query_kind,cutoff,group,found_over_expected,chosen",
    ),
    "fits": (fits, "setting,database,area_kind,k,r_database"),
    "region_lengths": (
        region_lengths,
        "setting,database,bin,x,regions,mean_region_length,from",
    ),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--before", type=Path, help="left out: no before_after.csv")
    for name in ("--after", "--out"):
        parser.add_argument(name, required=True, type=Path)
    parser.add_argument("--alphabets", nargs="+", required=True)
    parser.add_argument("--databases", nargs="+", default=["ecoli", "yeast"], choices=KINDS)
    parser.add_argument("--chosen", nargs="+", required=True, choices=AREAS)
    args = parser.parse_args()
    if len(args.chosen) != len(args.alphabets):
        parser.error("--chosen needs one count for each of --alphabets, in the same order")
    args.chosen = dict(zip(args.alphabets, args.chosen))
    args.out.mkdir(parents=True, exist_ok=True)
    for name, (make, header) in TABLES.items():
        if name == "before_after" and not args.before:
            continue
        rows = [row for alphabet in args.alphabets for row in make(args, alphabet)]
        with open(args.out / f"{name}.csv", "w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(header.split(","))
            writer.writerows(rows)
        print(f"{name}.csv\t{len(rows)} rows")


if __name__ == "__main__":
    main()
