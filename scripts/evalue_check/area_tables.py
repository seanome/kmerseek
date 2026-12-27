#!/usr/bin/env python3
"""Put the counts of run_checks.sbatch side by side for each count of places (--ka-area).

    python area_tables.py --residues DIR [--one-floor DIR] --score-length DIR --out DIR \
        --alphabets protein20 hp_lehninger2 --chosen score-length residues

Each DIR holds ALPHABET.AREA.DATABASE/, one run_checks.sbatch folder each: --residues the runs
with --ka-area residues, --score-length those with score-length. --one-floor holds score-length
runs of a kmerseek built before commit fa50cd1, which put one floor of one place under the
product of the query's and the database's places instead of one under each. The fits do not say
which of the two made them; settings.txt in each folder has the binary's sha256, which is not
compared. Runs of one alphabet with different KSIZE in settings.txt are refused; folders without
a settings.txt, made before run_checks.sbatch wrote one, are not checked for it.

Writes into --out: options.csv (every count), choice.csv (the rule of `choose` on E. coli),
fits.csv and region_lengths.csv, which leaves out score bins that hold no region. The alphabets are
in the order of ALPHABET_GROUPS, whatever the order of --alphabets.
"""

import argparse
import csv
from fractions import Fraction
from pathlib import Path

AREAS = ("residues", "score-length")
# The order of the alphabets in every table and figure, in groups by number of letters.
ALPHABET_GROUPS = (
    ("protein20",),
    ("massspec18", "uniprot18", "hsdm17", "wass14", "mmseqs12", "sdm12"),
    (
        "funcgroups8", "gbmr7", "dayhoff6", "aro_hyd_arg_chg_pol5", "wwmj5", "aro_hyd_chg_pol4",
        "gbmr4", "polarity4",
    ),
    (
        "hp_lehninger_hpc3", "hp_pbotc_1st_ed_hpc3", "hp_kyte_doolittle2", "hp_lehninger2",
        "hp_lehninger_c_nonpolar2", "hp_pbotc_1st_ed2", "hp_thomas_dill2", "hp_thomas_dill_no_c2",
    ),
    ("cys2",),
)  # fmt: skip
# Found over expected above this fails: E-values are too low. A quarter over what was promised
# was set as the limit before these runs. On docs/ka_area/options.csv any limit from 1.177 to
# 1.457 gives every alphabet the same choice; with the tables at longer k, from 1.177 to 1.260.
LIMIT = Fraction("1.25")
ROWS = 15  # rows of a found_over_expected.py table for one class: 3 cutoffs x 5 groups
# Name of an option in the tables, the argument its runs are in, and their --ka-area.
OPTIONS = (
    ("residues", "residues", "residues"),
    ("score-length, one floor", "one_floor", "score-length"),
    ("score-length", "score_length", "score-length"),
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


def alphabet_rank(name):
    """(group, place in it, k) of an alphabet's name, which may end in its k: "hp_lehninger2.k19"."""
    alphabet, _, k = name.partition(".k")
    for i, group in enumerate(ALPHABET_GROUPS):
        if alphabet in group:
            return i, group.index(alphabet), int(k or 0)
    raise SystemExit(f"{alphabet} is not in ALPHABET_GROUPS")


def closer(before, after):
    """Whether `after` is nearer to 1 than `before`; read as decimals, so ties are ties."""
    was, now = (abs(Fraction(x) - 1) for x in (before, after))
    return "same" if was == now else "yes" if now < was else "no"


def counts(path, kind):
    """(cutoff, group) to the row of a found_over_expected.py table."""
    with open(path, newline="") as f:
        rows = [r for r in csv.DictReader(f, delimiter="\t") if r["class"] == kind]
    if len(rows) != ROWS:
        raise ValueError(f"{path}: {len(rows)} rows for {kind}, not {ROWS}; did its job finish?")
    return {(r["cutoff"], r["group"]): r for r in rows}


def folder(args, alphabet, option, database):
    """The run_checks.sbatch folder of one option, alphabet and database."""
    root, area = next(o[1:] for o in OPTIONS if o[0] == option)
    return getattr(args, root) / f"{alphabet}.{area}.{database}"


def table(args, alphabet, option, file):
    """The path of `file` in the folder of the database it was searched against."""
    database = file.split(".on.")[1].removesuffix(".tsv").removesuffix(".classes")
    return folder(args, alphabet, option, database) / file


def options(args, alphabet):
    for option, _, _ in args.options:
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
    moves = [closer(a, b) for a, b in zip(old, new, strict=True)]
    lifted = sum(a <= LIMIT < b for a, b in zip(old, new, strict=True))
    fails = [any(x > LIMIT for x in ratios) for ratios in (old, new)]
    if fails[0] != fails[1]:
        take_new = fails[0]
    else:
        take_new = moves.count("yes") > moves.count("no") and lifted == 0
    return AREAS[take_new], moves.count("yes"), moves.count("no"), lifted


def choice_row(rows):
    """The rule of `choose` on one alphabet's rows of options.csv: random and shuffled queries
    with E. coli as the database, every cutoff, all queries together and by length. The groups
    overlap (all queries hold each length group, E <= 10 holds E <= 1), so they are not
    independent votes."""
    rows = [
        r
        for r in rows
        if r["database"] == "ecoli" and r["query_kind"].startswith(("random", "shuffled"))
    ]
    ratios = [[r["found_over_expected"] for r in rows if r["option"] == area] for area in AREAS]
    above = [sum(Fraction(x) > LIMIT for x in option) for option in ratios]
    picked, *moves = choose(*ratios)
    default = next(r["option"] for r in rows if r["chosen"] == "yes")
    return rows[0]["alphabet"], len(ratios[0]), *above, *moves, picked, default


def choice(args, alphabet):
    if "ecoli" in args.databases:
        header = TABLES["options"][1].split(",")
        yield choice_row([dict(zip(header, row)) for row in options(args, alphabet)])


def fit_rows(args, alphabet, option):
    """(database, rows of its fit CSV) for the real and the random databases."""
    for database in (d + end for d in args.databases for end in ("", ".random_db")):
        path = folder(args, alphabet, option, database) / f"{database}.fit.csv"
        with open(path, newline="") as f:
            yield database, list(csv.DictReader(f))


def fits(args, alphabet):
    for option, _, area in args.options:
        for database, rows in fit_rows(args, alphabet, option):
            if rows[0].get("ka_area") != area:
                raise SystemExit(f"{alphabet} on {database} is not a {area} fit")
            yield alphabet, database, option, rows[0]["k"], rows[0]["r_database"]


def check_ksizes(args, alphabet):
    """Stop when the runs compared for one alphabet were made at different k."""
    found = set()
    for option, _, _ in args.options:
        for database in (d + end for d in args.databases for end in ("", ".random_db")):
            path = folder(args, alphabet, option, database) / "settings.txt"
            if path.exists():
                found |= {x for x in path.read_text().splitlines() if x.startswith("KSIZE=")}
    if len(found) > 1:
        raise SystemExit(f"{alphabet}: runs at different k: {', '.join(sorted(found))}")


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
    parser.add_argument("--one-floor", type=Path)
    for name in ("--residues", "--score-length", "--out"):
        parser.add_argument(name, required=True, type=Path)
    parser.add_argument("--alphabets", nargs="+", required=True)
    parser.add_argument("--databases", nargs="+", default=["ecoli", "yeast"], choices=KINDS)
    parser.add_argument("--chosen", nargs="+", required=True, choices=AREAS)
    args = parser.parse_args()
    if len(args.chosen) != len(args.alphabets):
        parser.error("--chosen needs one count for each of --alphabets, in the same order")
    args.chosen = dict(zip(args.alphabets, args.chosen))
    args.alphabets.sort(key=alphabet_rank)
    args.options = [o for o in OPTIONS if getattr(args, o[1])]
    for alphabet in args.alphabets:
        check_ksizes(args, alphabet)
    # Every table is made before the first is written, so a refused run leaves none behind.
    tables = {
        name: [row for alphabet in args.alphabets for row in make(args, alphabet)]
        for name, (make, _) in TABLES.items()
    }
    args.out.mkdir(parents=True, exist_ok=True)
    for name, rows in tables.items():
        header = TABLES[name][1]
        with open(args.out / f"{name}.csv", "w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(header.split(","))
            writer.writerows(rows)
        print(f"{name}.csv\t{len(rows)} rows")


if __name__ == "__main__":
    main()
