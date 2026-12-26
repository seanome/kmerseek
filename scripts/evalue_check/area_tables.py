#!/usr/bin/env python3
"""Put the counts of run_checks.sbatch side by side for each count of places (--ka-area).

    python area_tables.py [--before DIR] --residues DIR --one-floor DIR --after DIR --out DIR \
        --alphabets hp_lehninger2 protein20 --chosen residues score-length

--before holds ALPHABET/, the others ALPHABET.AREA.DATABASE/ (one run_checks.sbatch folder each):
--residues the runs with --ka-area residues, --after those with score-length, --one-floor those
with score-length as it was first tried, with one floor under the product of the query's and the
database's places instead of one under each. Writes before_after.csv, options.csv, choice.csv,
fits.csv and region_lengths.csv into --out. The last leaves out score bins that hold no region.
"""

import argparse
import csv
from fractions import Fraction
from pathlib import Path

AREAS = ("residues", "score-length")
LIMIT = Fraction("1.25")  # found over expected above this fails: E-values are too low
# Name of an option in the tables, the argument its runs are in, and their --ka-area.
OPTIONS = (
    ("residues", "residues", "residues"),
    ("score-length, one floor", "one_floor", "score-length"),
    ("score-length", "after", "score-length"),
)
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


def folder(args, alphabet, option, database):
    """The run_checks.sbatch folder of one option, alphabet and database."""
    root, area = next(o[1:] for o in OPTIONS if o[0] == option)
    return getattr(args, root) / f"{alphabet}.{area}.{database}"


def table(args, alphabet, option, file):
    """The path of `file` in the folder of the database it was searched against."""
    database = file.split(".on.")[1].removesuffix(".tsv").removesuffix(".classes")
    return folder(args, alphabet, option, database) / file


def before_after(args, alphabet):
    for database in args.databases:
        for kind, file, label in KINDS[database]:
            old = counts(args.before / alphabet / file, label)
            area = args.chosen[alphabet]
            new = counts(table(args, alphabet, area, file), label)
            for key, was in old.items():
                now = new[key]
                ratios = was["found_over_expected"], now["found_over_expected"]
                yield (
                    alphabet, database, kind, *key, was["queries"], was["pairs"], ratios[0],
                    now["pairs"], ratios[1], closer(*ratios),
                )  # fmt: skip


def options(args, alphabet):
    for option, _, _ in OPTIONS:
        for database in args.databases:
            for kind, file, label in KINDS[database]:
                for key, row in counts(table(args, alphabet, option, file), label).items():
                    chosen = "yes" if option == args.chosen[alphabet] else "no"
                    found = row["queries"], row["pairs"], row["found_over_expected"]
                    yield alphabet, option, database, kind, *key, *found, chosen


def choose(old, new):
    """Which count to take, from two lists of found over expected for the same groups.

    A count with no group above LIMIT beats one that has any. If both have one, or neither
    does, "score-length" (`new`) is taken when it is closer to 1 in more groups than it is
    further away in, and lifts no group above LIMIT that "residues" (`old`) kept below it.
    Returns the choice, how many groups are closer and further, and how many are lifted.
    """
    old, new = ([Fraction(x) for x in ratios] for ratios in (old, new))
    moves = [closer(a, b) for a, b in zip(old, new)]
    lifted = sum(a <= LIMIT < b for a, b in zip(old, new))
    fails = [any(x > LIMIT for x in ratios) for ratios in (old, new)]
    if fails[0] != fails[1]:
        take_new = fails[0]
    else:
        take_new = moves.count("yes") > moves.count("no") and lifted == 0
    return AREAS[take_new], moves.count("yes"), moves.count("no"), lifted


def choice(args, alphabet):
    """The rule of `choose` on random and shuffled queries with E. coli as the database."""
    kinds = [k for k in KINDS["ecoli"] if k[0].startswith(("random", "shuffled"))]
    ratios = [
        [
            row["found_over_expected"]
            for _, file, label in kinds
            for row in counts(table(args, alphabet, area, file), label).values()
        ]
        for area in AREAS
    ]
    above = [sum(Fraction(x) > LIMIT for x in option) for option in ratios]
    picked, *moves = choose(*ratios)
    yield alphabet, len(ratios[0]), *above, *moves, picked, args.chosen[alphabet]


def fit_rows(args, alphabet, option):
    """(database, rows of its fit CSV) for the real and the random databases."""
    for database in (d + end for d in args.databases for end in ("", ".random_db")):
        path = folder(args, alphabet, option, database) / f"{database}.fit.csv"
        with open(path, newline="") as f:
            yield database, list(csv.DictReader(f))


def fits(args, alphabet):
    for option, _, area in OPTIONS:
        for database, rows in fit_rows(args, alphabet, option):
            if rows[0]["ka_area"] != area:
                raise SystemExit(f"{alphabet} on {database} is not a {area} fit")
            yield alphabet, database, option, rows[0]["k"], rows[0]["r_database"]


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
        "alphabet,option,database,query_kind,cutoff,group,queries,pairs,found_over_expected,chosen",
    ),
    "choice": (
        choice,
        "alphabet,groups,residues_above_1.25,score_length_above_1.25,"
        "score_length_closer,score_length_further,score_length_lifted_above_1.25,"
        "rule_picks,default",
    ),
    "fits": (fits, "setting,database,option,k,r_database"),
    "region_lengths": (
        region_lengths,
        "setting,database,bin,x,regions,mean_region_length,from",
    ),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--before", type=Path, help="left out: no before_after.csv")
    for name in ("--residues", "--one-floor", "--after", "--out"):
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
