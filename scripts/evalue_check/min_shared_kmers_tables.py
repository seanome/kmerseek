#!/usr/bin/env python3
"""Compare E-values fitted on pairs sharing at least 1 k-mer with those fitted on at least 2.

    python min_shared_kmers_tables.py RESULTS --out DIR

RESULTS holds one folder per setting, named ALPHABET.kK with .seedN, .scaledN and .queriesN added
when they are not 1, 1 and 200. In it are the folders pairs1 and pairs2: what run_checks.sbatch
wrote with INDEX_ARGS="--ka-min-shared-kmers 1" and "... 2". Every table gives pairs found divided
by pairs promised: a search promises E chance pairs per query at E-value E, so 1 is right on
proteins with no relatives in the database. Writes into DIR:
  readings.tsv  every search, cutoff and query-length group
  summary.md    per setting and database, how many of the all-lengths rows get closer to 1 with 2
  fits.md       K and r_database of each fit
"""

import argparse
import csv
import math
import re
import sys
from collections import Counter
from pathlib import Path

from alphabet_order import rank

DATABASES = {
    "ecoli": "E. coli",
    "ecoli.random_db": "random E. coli",
    "yeast": "yeast",
    "yeast.random_db": "random yeast",
}
ALL_LENGTHS = "pooled"
SETTING = re.compile(
    r"(?P<alphabet>\w+)\.k(?P<k>\d+)(\.seed(?P<seed>\d+))?(\.scaled(?P<scaled>\d+))?"
    r"(\.queries(?P<ka_queries>\d+))?"
)


def searches(database):
    """(queries, file name, class of pairs) of each search on this database."""
    if database.endswith(".random_db"):
        return [("random E. coli", f"ecoli.sub8.random.on.{database}", "all")]
    other = "yeast" if database == "ecoli" else "ecoli"
    name = DATABASES[other]
    own = [("shuffled E. coli", "ecoli.sub8.shuffled.on.ecoli", "all")]
    return [
        *(own if database == "ecoli" else []),
        (f"shuffled {name}", f"{other}.sub8.shuffled.on.{database}", "all"),
        (f"reversed {name}", f"{other}.sub8.reversed.on.{database}", "all"),
        (
            f"real {name}, not annotated alike",
            f"{other}.sub8.on.{database}.classes",
            "unannotated",
        ),
    ]


def read(path, pair_class):
    """(cutoff, length group) to (queries, pairs found, pairs promised, found over promised)."""
    with open(path, newline="") as f:
        table = {
            (float(r["cutoff"]), r["group"]): (
                int(r["queries"]),
                int(r["pairs"]),
                float(r["expected"]),
                float(r["found_over_expected"]),
            )
            for r in csv.DictReader(f, delimiter="\t")
            if r["class"] == pair_class
        }
    if not table:
        raise ValueError(f"{path}: no rows of class {pair_class}")
    return table


def verdict(one, two):
    """Which fit is closer to 1, on the numbers before rounding. No queries, no answer."""
    if math.isnan(one) or math.isnan(two):
        return "no queries"
    off_one, off_two = abs(one - 1), abs(two - 1)
    # 0.9 and 1.1 are equally far from 1, but not to the last bit.
    if math.isclose(off_one, off_two, rel_tol=0, abs_tol=1e-9):
        return "same"
    return "2" if off_two < off_one else "1"


def setting(folder):
    """(alphabet, k, seed, scaled, fitted proteins) from a folder name."""
    match = SETTING.fullmatch(folder.name)
    if not match:
        raise ValueError(f"{folder}: not ALPHABET.kK[.seedN][.scaledN][.queriesN]")
    numbers = (int(match[g] or 1) for g in ("k", "seed", "scaled"))
    return (match["alphabet"], *numbers, int(match["ka_queries"] or 200))


def in_order(folder):
    """Sort key: Olga's alphabet order, then k, seed, scaled and fitted proteins."""
    alphabet, *numbers = setting(folder)
    return (rank(alphabet), *numbers)


def databases(folder):
    """(file name, name in words) of each database searched with either fit in this setting."""
    return [
        (database, name)
        for database, name in DATABASES.items()
        if any(folder.glob(f"pairs[12]/*.on.{database}.tsv"))
    ]


def readings(folder):
    """One row per search, cutoff and length group of one setting."""
    rows = []
    for database, name in databases(folder):
        for queries, stem, pair_class in searches(database):
            one, two = (
                read(folder / pairs / f"{stem}.tsv", pair_class)
                for pairs in ("pairs1", "pairs2")
            )
            if one.keys() != two.keys():
                raise ValueError(
                    f"{folder}: {stem} has other rows in pairs1 and pairs2"
                )
            for (cutoff, group), (n, found, promised, ratio) in one.items():
                n_two, found_two, _, ratio_two = two[cutoff, group]
                if n != n_two:
                    raise ValueError(f"{folder}: {stem}, {n} and {n_two} queries")
                rows.append(
                    (*setting(folder), name, queries, cutoff, group, n, promised)
                    + (found, ratio, found_two, ratio_two, verdict(ratio, ratio_two))
                )
    return rows


HEADER = (
    "alphabet k seed scaled ka_queries database queries cutoff query_length n_queries promised "
    "found_1 found_over_promised_1 found_2 found_over_promised_2 closer_to_1"
).split()


def fit_of(folder, pairs, database):
    """(K, r_database) as text, or None when the index stored no fit."""
    path = folder / pairs / f"{database}.fit.csv"
    if not path.exists():
        log = (folder / pairs / f"{database}.index.log").read_text()
        if "nothing stored" not in log:
            raise ValueError(f"{path} is missing and the index log does not say why")
        return None
    with open(path, newline="") as f:
        fit = next(csv.DictReader(f))
    return f"{float(fit['k']):.3g}", f"{float(fit['r_database']):.3f}"


def label(alphabet, k, seed, scaled, ka_queries):
    text = f"{alphabet}, k = {k}"
    text += f", seed {seed}" if seed != 1 else ""
    text += f", scaled {scaled}" if scaled != 1 else ""
    return text + (f", --ka-queries {ka_queries}" if ka_queries != 200 else "")


def fits(folder):
    return [
        (label(*setting(folder)), name, pairs[-1], *(fit or ("no fit stored", "")))
        for database, name in databases(folder)
        for pairs in ("pairs1", "pairs2")
        for fit in [fit_of(folder, pairs, database)]
    ]


def summary(folder, rows):
    """One row per database: which fit is closer, and the chance queries at E <= 1."""
    out = []
    named = [dict(zip(HEADER, row)) for row in rows]
    pooled = [row for row in named if row["query_length"] == ALL_LENGTHS]
    for database, name in databases(folder):
        mine = [row for row in pooled if row["database"] == name]
        count = Counter(r["closer_to_1"] for r in mine)
        chance = f"{'random' if 'random' in name else 'shuffled'} E. coli"
        (at_one,) = (r for r in mine if r["queries"] == chance and r["cutoff"] == 1)
        ratios = [f"{at_one[f'found_over_promised_{n}']:.2f}" for n in (1, 2)]
        stored = [
            "yes" if fit_of(folder, pairs, database) else "no"
            for pairs in ("pairs1", "pairs2")
        ]
        out.append(
            (label(*setting(folder)), name, count["2"], count["1"], count["same"])
            + (*ratios, *stored)
        )
    return out


def markdown(header, rows):
    lines = [f"| {' | '.join(map(str, row))} |" for row in (header, *rows)]
    return "\n".join([lines[0], "|" + "---|" * len(header), *lines[1:]]) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    folders = sorted((p for p in args.results.iterdir() if p.is_dir()), key=in_order)
    if not folders:
        sys.exit(f"{args.results} holds no results; {args.out} is left as it was")
    args.out.mkdir(parents=True, exist_ok=True)

    by_folder = {folder: readings(folder) for folder in folders}
    with open(args.out / "readings.tsv", "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(row for rows in by_folder.values() for row in rows)
    header = ["setting", "database", "closer with 2", "closer with 1", "same"]
    header += ["found / promised at E ≤ 1, pairs sharing at least 1 k-mer", "at least 2"]
    header += ["fit stored, at least 1 k-mer", "at least 2"]
    rows = [row for folder in folders for row in summary(folder, by_folder[folder])]
    (args.out / "summary.md").write_text(markdown(header, rows))
    header = ["setting", "database", "k-mers a pair must share", "K", "r_database"]
    rows = [row for folder in folders for row in fits(folder)]
    (args.out / "fits.md").write_text(markdown(header, rows))


if __name__ == "__main__":
    main()
