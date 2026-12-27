#!/usr/bin/env python3
"""Tables of found over expected for the PR, from the folders run_checks.sbatch wrote.

    python make_tables.py --root ROOT --before BEFORE --chosen protein20=closed-form ... --out DIR

ROOT/ecoli and ROOT/yeast hold one ALPHABET.OPTION folder each, BEFORE one folder per alphabet,
ALPHABET or ALPHABET.default, made with the binary the branch starts from. An alphabet with no folder there takes `fitted` as
its "before", since that option is what the older binary always did; each one is printed.
Writes table1.tsv (before and after) and why.tsv (every option), one row per group and kind of
query, and prints the count of rows that moved closer to 1 and every reading above LIMIT.
The k-mer size is the one in alphabets.tsv. A setting at another size is named ALPHABET_kSIZE, as
in hp_lehninger2_k19, in the folder names and in --chosen.
`scored_with` in why.tsv says what gave the E-values: a run of `fitted` whose folder has no
DB.fit.csv found no line, and its searches kept regions as exact runs.
Stops when BEFORE is not a folder, or a chosen alphabet lacks the run it needs.
"""

import argparse
import csv
import re
from pathlib import Path

GROUPS = ("pooled", "under 150", "150 to 299", "300 to 499", "500 and more")
CUTOFFS = ("10.0", "1.0", "0.1")
# A reading above this fails: it finds over 1.25 times the chance pairs the E-values promise, so
# they are too low. A quarter over was fixed as the allowance before any reading was taken; it is a
# choice, not derived from the counting noise. The control asks for 1 / LIMIT to LIMIT.
LIMIT = 1.25
# The order of the alphabets in every table and figure, in groups by number of letters: 20, 12 to
# 18, 4 to 8, 2 or 3, then the control. The order in alphabets.tsv plays no part.
ALPHABET_GROUPS = (
    ("protein20",),
    ("massspec18", "uniprot18", "hsdm17", "wass14", "mmseqs12", "sdm12"),
    ("funcgroups8", "gbmr7", "dayhoff6", "aro_hyd_arg_chg_pol5", "wwmj5", "aro_hyd_chg_pol4",
     "gbmr4", "polarity4"),
    ("hp_lehninger_hpc3", "hp_pbotc_1st_ed_hpc3", "hp_kyte_doolittle2", "hp_lehninger2",
     "hp_lehninger_c_nonpolar2", "hp_pbotc_1st_ed2", "hp_thomas_dill2", "hp_thomas_dill_no_c2"),
    ("cys2",),
)  # fmt: skip
# database, query kind, file, class in the file
KINDS = {
    "ecoli": (
        ("shuffled", "yeast.sub8.shuffled.on.ecoli.tsv", "all"),
        ("shuffled, own species", "ecoli.sub8.shuffled.on.ecoli.tsv", "all"),
        ("random on random", "ecoli.sub8.random.on.ecoli.random_db.tsv", "all"),
        ("reversed real", "yeast.sub8.reversed.on.ecoli.tsv", "all"),
        ("real unannotated", "yeast.sub8.on.ecoli.classes.tsv", "unannotated"),
    ),
    "yeast": (
        ("shuffled", "ecoli.sub8.shuffled.on.yeast.tsv", "all"),
        ("random on random", "ecoli.sub8.random.on.yeast.random_db.tsv", "all"),
        ("reversed real", "ecoli.sub8.reversed.on.yeast.tsv", "all"),
        ("real unannotated", "ecoli.sub8.on.yeast.classes.tsv", "unannotated"),
    ),
}


def read(folder, name, wanted):
    """(cutoff, group) to (queries, pairs, found over expected)."""
    with open(folder / name, newline="") as f:
        return {
            (r["cutoff"], r["group"]): (
                int(r["queries"]),
                int(r["pairs"]),
                float(r["found_over_expected"]),
            )
            for r in csv.DictReader(f, delimiter="\t")
            if r["class"] == wanted
        }


def ksize_of(setting):
    """The k-mer size a setting was measured at."""
    named = re.search(r"_k(\d+)$", setting)
    if named:
        return int(named[1])
    with open(Path(__file__).with_name("alphabets.tsv")) as f:
        return int(dict(line.split() for line in f)[setting])


def place(setting):
    """Sort key of a setting: its alphabet's group, its place there, and the k-mer size."""
    alphabet = re.sub(r"_k\d+$", "", setting)
    for group, names in enumerate(ALPHABET_GROUPS):
        if alphabet in names:
            return group, names.index(alphabet), ksize_of(setting)
    raise ValueError(f"{alphabet} is not in ALPHABET_GROUPS")


def scored_with(folder, option, name):
    """What gave the E-values in `name`, a QUERIES.on.DATABASE table of `folder`."""
    if option == "closed-form":
        return "closed form"
    database = re.search(r"\.on\.(\w+(\.random_db)?)", name)[1]
    return "line" if (folder / f"{database}.fit.csv").exists() else "exact runs, no line"


def closer(before, after):
    if before == after:
        return "same"
    return "yes" if abs(after - 1) < abs(before - 1) else "no"


def write(path, header, rows):
    with open(path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--before", type=Path, required=True)
    parser.add_argument("--chosen", nargs="+", required=True, metavar="ALPHABET=OPTION")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    chosen = dict(c.split("=") for c in args.chosen)
    if not args.before.is_dir():
        parser.error(f"--before {args.before} is not a folder")

    table1, why = [], []
    for alphabet, option in sorted(chosen.items(), key=lambda c: place(c[0])):
        for db, kinds in KINDS.items():
            folders = {
                o: args.root / db / f"{alphabet}.{o}" for o in ("fitted", "closed-form")
            }
            folders = {o: f for o, f in folders.items() if f.is_dir()}
            if option not in folders:
                parser.error(f"no run of {alphabet}.{option} in {args.root / db}")
            named = (args.before / alphabet, args.before / f"{alphabet}.default")
            old = next((f for f in named if f.is_dir()), None)
            if old is None:
                if "fitted" not in folders:
                    parser.error(f"{alphabet} on {db} has no run to use as its before")
                old = folders["fitted"]
                print(f"before of {alphabet} on {db}: {old}")
            for kind, name, wanted in kinds:
                read_all = {o: read(f, name, wanted) for o, f in folders.items()}
                with_what = {o: scored_with(f, o, name) for o, f in folders.items()}
                before, after = read(old, name, wanted), read_all[option]
                for cutoff in CUTOFFS:
                    for group in GROUPS:
                        n, pairs, ratio = before[cutoff, group]
                        _, pairs_after, ratio_after = after[cutoff, group]
                        table1.append(
                            (alphabet, ksize_of(alphabet), db, kind, cutoff, group, n, pairs, ratio,
                             pairs_after, ratio_after, closer(ratio, ratio_after))
                        )  # fmt: skip
                        for o, got in read_all.items():
                            mark = "yes" if o == option else "no"
                            why.append(
                                (alphabet, ksize_of(alphabet), o, db, kind, cutoff, group,
                                 got[cutoff, group][2], mark, with_what[o])
                            )  # fmt: skip
    write(
        args.out / "table1.tsv",
        "setting k database query_kind cutoff group queries pairs_before "
        "found_over_expected_before pairs_after found_over_expected_after closer_to_1".split(),
        table1,
    )
    write(
        args.out / "why.tsv",
        "setting k option database query_kind cutoff group found_over_expected chosen "
        "scored_with".split(),
        why,
    )
    yes = sum(r[-1] == "yes" for r in table1)
    changed = [r for r in table1 if r[-1] != "same"]
    top = max(table1, key=lambda r: r[10])
    print(f"{yes} of {len(table1)} rows moved closer to 1 ({len(changed)} changed);")
    print(f"the highest reading after is {top[10]} ({', '.join(map(str, top[:6]))})")
    for row in table1:
        if row[10] > LIMIT:
            print("ABOVE", LIMIT, *row, sep="\t")
    for row in why:
        if row[7] > LIMIT:
            print("OPTION ABOVE", LIMIT, *row, sep="\t")


if __name__ == "__main__":
    main()
