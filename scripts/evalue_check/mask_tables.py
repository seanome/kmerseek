#!/usr/bin/env python3
"""The tables of the mask experiment, in Markdown, from the folders mask_experiment.sh wrote.

    python mask_tables.py control ROOT      with the mask against without, on random proteins
    python mask_tables.py verdict ROOT [--databases ecoli]
    python mask_tables.py options ROOT      one row per group, one column per option
    python mask_tables.py readings ROOT --chosen gbmr4=A hp=A > READINGS.tsv

ROOT is the table that `readings` wrote, or the folder of the searches: one folder per alphabet
(gbmr4, hp), each with the folders A, B, C and D, which the tables call by the names in NAMES. An option passes when every group of every query
kind and cutoff reads at most 1.25, on every database given.
"""

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

from found_over_expected import CUTOFFS, GROUPS

OPTIONS = "ABCD"
# mask_experiment.sh names its folders by letter; a reader of the tables needs the setting.
NAMES = {
    "A": "default",
    "B": "region-scaled",
    "C": "region-scaled with mask",
    "D": "default with mask",
}
LETTERS = {name: letter for letter, name in NAMES.items()}
SPECIES = {"ecoli": "E. coli", "yeast": "yeast"}
LIMIT = 1.25
AGREE = 0.05
# Olga's fixed order: 4 to 8 letters before 2 to 3.
ALPHABETS = ("gbmr4", "hp")
READINGS = ("alphabet", "option", "database", "query_kind", "cutoff", "group", "queries",
            "pairs", "expected", "found_over_expected", "chosen")  # fmt: skip
# (database, query kind, file, class) in the order of the tables.
KINDS = tuple(
    (database, kind, f"{stem}.on.{target}", wanted)
    for database, other in (("ecoli", "yeast"), ("yeast", "ecoli"))
    for kind, stem, target, wanted in (
        ("random", "ecoli.sub8.random", f"{database}.random_db.tsv", "all"),
        *(
            [("shuffled E. coli", "ecoli.sub8.shuffled", "ecoli.tsv", "all")]
            if database == "ecoli"
            else []
        ),
        (f"shuffled {SPECIES[other]}", f"{other}.sub8.shuffled", f"{database}.tsv", "all"),
        (f"reversed {SPECIES[other]}", f"{other}.sub8.reversed", f"{database}.tsv", "all"),
        (f"real {SPECIES[other]}, membrane pairs", f"{other}.sub8", f"{database}.classes.tsv",
         "unannotated_membrane"),
        (f"real {SPECIES[other]}, other pairs", f"{other}.sub8", f"{database}.classes.tsv",
         "unannotated_other"),
    )
)  # fmt: skip


def cell(row):
    return (
        int(row["queries"]),
        int(row["pairs"]),
        float(row["expected"]),
        float(row["found_over_expected"]),
    )


def read(root):
    """(alphabet, database, kind, cutoff, group) to option to (queries, pairs, expected, ratio)."""
    table = defaultdict(dict)
    if root.is_file():
        with open(root, newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                key = (row["alphabet"], row["database"], row["query_kind"],
                       float(row["cutoff"]), row["group"])  # fmt: skip
                table[key][LETTERS[row["option"]]] = cell(row)
        return table
    for alphabet in ALPHABETS:
        for option in OPTIONS:
            for database, kind, name, wanted in KINDS:
                path = root / alphabet / option / name
                if not path.exists():
                    continue
                with open(path, newline="") as f:
                    for row in csv.DictReader(f, delimiter="\t"):
                        if row["class"] != wanted:
                            continue
                        key = (
                            alphabet,
                            database,
                            kind,
                            float(row["cutoff"]),
                            row["group"],
                        )
                        table[key][option] = cell(row)
    return table


def keys(table):
    """The keys of the table in reading order."""
    return [
        key
        for alphabet in ALPHABETS
        for database, kind, _, _ in KINDS
        for cutoff in CUTOFFS
        for group in GROUPS
        if (key := (alphabet, database, kind, cutoff, group)) in table
    ]


def chance_of_count(found, expected):
    """Pr(this many pairs or more) when `expected` are right, for a Poisson count."""

    def term(n):
        return math.exp(n * math.log(expected) - expected - math.lgamma(n + 1))

    if found <= expected:
        return 1.0 - sum(term(n) for n in range(found))
    # Past the mean the terms shrink, so sum the tail itself: 1 - sum would lose it.
    total, n = 0.0, found
    while (step := term(n)) > total * 1e-16:
        total += step
        n += 1
    return total


def chance_above_limit(expected):
    """Pr(a row reads above 1.25) when `expected` pairs are right."""
    return chance_of_count(math.floor(LIMIT * expected) + 1, expected)


def closer(before, after):
    if abs(before - 1) == abs(after - 1):
        return "same"
    return "yes" if abs(after - 1) < abs(before - 1) else "no"


def markdown(header, rows):
    yield "| " + " | ".join(header) + " |"
    yield "|" + "---|" * len(header)
    for row in rows:
        yield "| " + " | ".join(str(cell) for cell in row) + " |"


def gap(plain, masked):
    """How far the masked reading is from the plain one, as a share of the plain one."""
    if plain == masked:
        return 0.0
    return abs(masked / plain - 1) if plain else math.inf


def control(table):
    """C must agree with B, and D with A, within 5% in every row of the random proteins."""
    rows, worst = [], 0.0
    for key in keys(table):
        if key[2] != "random":
            continue
        r = {o: table[key][o] for o in OPTIONS}
        gaps = [gap(r[plain][3], r[masked][3]) for plain, masked in ("BC", "AD")]
        worst = max(worst, *(g for g in gaps if g < math.inf))
        verdict = "yes" if max(gaps) <= AGREE else "NO"
        rows.append((*key[:2], f"{key[3]:g}", key[4], *(r[o][1] for o in OPTIONS),
                     *(f"{r[o][3]:.3f}" for o in OPTIONS), verdict))  # fmt: skip
    header = ["alphabet", "database", "E ≤", "group", *(f"pairs, {n}" for n in NAMES.values()),
              *NAMES.values(), "within 5%"]  # fmt: skip
    yield from markdown(header, rows)
    yield f"\nLargest gap where both searches found pairs: {worst:.3f}."


def verdict(table, databases):
    """Per alphabet and option: how many rows are above 1.25, the highest, and which."""
    failing = []
    rows = []
    for alphabet in ALPHABETS:
        for option in OPTIONS:
            mine = [
                (key, table[key][option])
                for key in keys(table)
                if key[0] == alphabet and key[1] in databases and option in table[key]
            ]
            if not mine:
                continue
            above = [(key, cell) for key, cell in mine if cell[3] > LIMIT]
            pooled = [cell[3] for key, cell in mine if key[4] == "pooled"]
            mean = sum(abs(ratio - 1) for ratio in pooled) / len(pooled)
            sure = [x for x in above if chance_of_count(x[1][1], x[1][2]) < 0.01]
            rows.append((alphabet, NAMES[option], len(mine), len(above),
                         f"{sum(chance_above_limit(cell[2]) for _, cell in mine):.1f}", len(sure),
                         f"{max(cell[3] for _, cell in mine):.2f}", f"{mean:.3f}",
                         "no" if above else "yes"))  # fmt: skip
            failing += [
                (alphabet, NAMES[option], key[1], key[2], f"{key[3]:g}", key[4], cell[1],
                 f"{cell[2]:.1f}", f"{cell[3]:.2f}", f"{chance_of_count(cell[1], cell[2]):.2g}")
                for key, cell in above
            ]  # fmt: skip
    header = ("alphabet", "option", "rows", "above 1.25",
              "above 1.25 by luck if all E-values were right", "of those, chance < 0.01",
              "highest", "mean distance from 1, pooled rows", "passes")  # fmt: skip
    yield from markdown(header, rows)
    yield ""
    header = ("alphabet", "option", "database", "query kind", "E ≤", "group", "pairs",
              "expected", "found over expected", "chance of this many or more")  # fmt: skip
    yield from markdown(header, failing)


def options(table):
    """One row per group: the default is before, the other three are after."""
    header = ("setting", "database", "query kind", "E ≤", "group", "queries",
              *(f"pairs, {n}" for n in NAMES.values()), *NAMES.values(),
              "closer to 1 than the default: " + "; ".join(NAMES[o] for o in "BCD"))  # fmt: skip
    rows, moved, highest = [], dict.fromkeys("BCD", 0), {}
    for key in keys(table):
        r = table[key]
        if set(r) != set(OPTIONS):
            raise SystemExit(f"{key} has only the options {sorted(r)}")
        answers = [closer(r["A"][3], r[o][3]) for o in "BCD"]
        for o, answer in zip("BCD", answers):
            moved[o] += answer == "yes"
            if o not in highest or r[o][3] > highest[o][0]:
                highest[o] = r[o][3], [key]
            elif r[o][3] == highest[o][0]:
                highest[o][1].append(key)
        rows.append((*key[:3], f"{key[3]:g}", key[4], r["A"][0], *(r[o][1] for o in OPTIONS),
                     *(f"{r[o][3]:.2f}" for o in OPTIONS), ", ".join(answers)))  # fmt: skip
    yield from markdown(header, rows)
    yield ""
    for o in "BCD":
        ratio, where = highest[o]
        named = "; ".join(f"{a}, {d}, {k}, E ≤ {c:g}, {g}" for a, d, k, c, g in where)
        yield (
            f"{NAMES[o]}: {moved[o]} of {len(rows)} rows moved closer to 1; the highest reading after is "
            f"{ratio:.2f} ({named})."
        )


def readings(table, chosen):
    """One row per alphabet, option and group, tab-separated. `read` takes it back."""
    yield "\t".join(READINGS)
    for alphabet in ALPHABETS:
        for option in OPTIONS:
            for key in keys(table):
                if key[0] != alphabet or option not in table[key]:
                    continue
                queries, pairs, expected, ratio = table[key][option]
                yield "\t".join(
                    (alphabet, NAMES[option], *key[1:3], f"{key[3]:g}", key[4], str(queries),
                     str(pairs), f"{expected:.4f}", f"{ratio:.4f}",
                     "yes" if chosen.get(alphabet) == option else "no")
                )  # fmt: skip


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("table", choices=("control", "verdict", "options", "readings"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--databases", nargs="+", default=["ecoli", "yeast"])
    parser.add_argument("--chosen", nargs="*", default=[], metavar="ALPHABET=OPTION")
    args = parser.parse_args()
    table = read(args.root)
    if not table:
        parser.error(f"no tables under {args.root}")
    lines = {
        "control": lambda: control(table),
        "verdict": lambda: verdict(table, args.databases),
        "options": lambda: options(table),
        "readings": lambda: readings(table, dict(c.split("=") for c in args.chosen)),
    }[args.table]()
    print("\n".join(lines))


if __name__ == "__main__":
    main()
