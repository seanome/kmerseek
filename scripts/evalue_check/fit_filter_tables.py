#!/usr/bin/env python3
"""Tables for the fit filter (--ka-min-shared-kmers) from the folders run_checks.sbatch writes.

    python fit_filter_tables.py RESULTS --before before --chosen hp_lehninger2=2 gbmr4=2 \
        protein20=1 --out DIR

RESULTS holds one folder per run: before/ALPHABET, filter1/ALPHABET and filter2/ALPHABET, each with
the files of run_checks.sbatch for every database. Writes table1.md (before and after), why.md
(both filters), fits.md (K and r_database) and summary.txt into DIR.
"""

import argparse
import csv
import re
from pathlib import Path

NAMES = {"hp_lehninger2": "HP", "gbmr4": "gbmr4", "protein20": "protein20"}
DATABASES = {"ecoli": "E. coli", "yeast": "yeast"}
GROUPS = ("pooled", "under 150", "150 to 299", "300 to 499", "500 and more")
LIMIT = 1.25


def kinds(database):
    """(query kind, file name, class of pairs) of each search on this database."""
    other = "yeast" if database == "ecoli" else "ecoli"
    rows = [(f"shuffled {DATABASES[other]}", f"{other}.sub8.shuffled.on.{database}")]
    if database == "ecoli":
        rows.append(("shuffled E. coli", "ecoli.sub8.shuffled.on.ecoli"))
    rows.append(("random on random", f"ecoli.sub8.random.on.{database}.random_db"))
    rows.append(
        (f"reversed {DATABASES[other]}", f"{other}.sub8.reversed.on.{database}")
    )
    rows = [(kind, name, "all") for kind, name in rows]
    real = f"{other}.sub8.on.{database}.classes"
    return [*rows, (f"real {DATABASES[other]}, unannotated", real, "unannotated")]


def read(path, pair_class):
    """(cutoff, group) to (queries, pairs, found over expected), in file order."""
    with open(path, newline="") as f:
        return {
            (float(r["cutoff"]), r["group"]): (
                int(r["queries"]),
                int(r["pairs"]),
                float(r["found_over_expected"]),
            )
            for r in csv.DictReader(f, delimiter="\t")
            if r["class"] == pair_class
        }


def verdict(before, after):
    """Whether `after` is closer to 1 than `before`, on the numbers before rounding."""
    was, now = abs(before - 1), abs(after - 1)
    return "same" if was == now else "yes" if now < was else "no"


def markdown(header, rows):
    lines = ["|".join(header), "|".join("-" for _ in header)]
    return "\n".join(lines + ["|".join(map(str, row)) for row in rows]) + "\n"


def before_after(results, before, chosen):
    rows, moved, readings = [], {"yes": 0, "no": 0, "same": 0}, []
    for alphabet, choice in chosen.items():
        for database in DATABASES:
            for kind, name, pair_class in kinds(database):
                old = read(results / before / alphabet / f"{name}.tsv", pair_class)
                new = read(
                    results / f"filter{choice}" / alphabet / f"{name}.tsv", pair_class
                )
                for (cutoff, group), (queries, n_old, was) in old.items():
                    n_queries, n_new, now = new[cutoff, group]
                    if n_queries != queries:
                        raise ValueError(
                            f"{name}: {queries} queries before, {n_queries} after"
                        )
                    closer = verdict(was, now)
                    moved[closer] += 1
                    row = (
                        NAMES[alphabet],
                        DATABASES[database],
                        kind,
                        f"{cutoff:g}",
                        group,
                    )
                    readings.append((now, ", ".join(row), was))
                    rows.append(
                        (
                            *row,
                            queries,
                            n_old,
                            f"{was:.2f}",
                            n_new,
                            f"{now:.2f}",
                            closer,
                        )
                    )
    return rows, moved, readings


def why(results, before, chosen):
    rows = []
    for alphabet, choice in chosen.items():
        for database in DATABASES:
            for kind, name, pair_class in kinds(database):
                if not kind.startswith(("random", "shuffled")):
                    continue
                for option in (1, 2):
                    folder = results / f"filter{option}" / alphabet
                    if option == 1 and not (folder / f"{name}.tsv").exists():
                        folder = results / before / alphabet
                    table = read(folder / f"{name}.tsv", pair_class)
                    for cutoff in sorted({c for c, _ in table}, reverse=True):
                        # One row for the five query-length groups, one column each.
                        values = [f"{table[cutoff, group][2]:.2f}" for group in GROUPS]
                        picked = "yes" if option == choice else "no"
                        rows.append(
                            (NAMES[alphabet], option, DATABASES[database], kind)
                            + (f"{cutoff:g}", *values, picked)
                        )
    return rows


def fits(results, before, chosen):
    rows = []
    for alphabet in chosen:
        for database in ("ecoli", "ecoli.random_db", "yeast", "yeast.random_db"):
            for option in (1, 2):
                path = results / f"filter{option}" / alphabet / f"{database}.fit.csv"
                if option == 1 and not path.exists():
                    path = results / before / alphabet / f"{database}.fit.csv"
                with open(path, newline="") as f:
                    fit = next(csv.DictReader(f))
                rows.append(
                    (
                        NAMES[alphabet],
                        re.sub(r"\.random_db$", ", random", database),
                        option,
                    )
                    + (f"{float(fit['k']):.5f}", f"{float(fit['r_database']):.4f}")
                )
    return rows


def summarize(rows, moved, readings):
    """The headline counts, the pooled rows of each setting, and every row above the limit."""
    reading, row, _ = max(readings)
    text = (
        f"{moved['yes']} of {len(rows)} rows moved closer to 1 ({moved['no']} moved away, "
        f"{moved['same']} did not change); the highest reading after is {reading:.2f} "
        f"(row {row}).\n"
    )
    text += "\nPooled rows only: closer to 1, away, the same\n"
    pooled = {}
    for alphabet, database, _, _, group, *_, closer in rows:
        if group == "pooled":
            pooled.setdefault((alphabet, database), []).append(closer)
    for (alphabet, database), found in pooled.items():
        counts = ", ".join(str(found.count(v)) for v in ("yes", "no", "same"))
        text += f"{alphabet}, {database}: {counts}\n"
    above = [r for r in readings if r[0] > LIMIT]
    new = sum(was <= LIMIT for _, _, was in above)
    gone = sum(was > LIMIT and now <= LIMIT for now, _, was in readings)
    text += f"\nRows above {LIMIT} after: {len(above)}, of which {new} were not above it before. "
    text += f"Rows that dropped below it: {gone}. After, before, row:\n"
    return text + "".join(f"{now:.4f} {was:.4f} {name}\n" for now, name, was in above)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results", type=Path)
    parser.add_argument("--before", default="before")
    parser.add_argument("--chosen", nargs="+", required=True, metavar="ALPHABET=FILTER")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    chosen = {a: int(n) for a, n in (item.split("=") for item in args.chosen)}
    args.out.mkdir(parents=True, exist_ok=True)

    rows, moved, readings = before_after(args.results, args.before, chosen)
    header = "setting|database|query kind|cutoff|group|queries|pairs before"
    header += (
        "|found over expected before|pairs after|found over expected after|closer to 1"
    )
    (args.out / "table1.md").write_text(markdown(header.split("|"), rows))
    header = [
        "alphabet",
        "option",
        "database",
        "query kind",
        "cutoff",
        *GROUPS,
        "chosen",
    ]
    (args.out / "why.md").write_text(
        markdown(header, why(args.results, args.before, chosen))
    )
    header = ["setting", "database", "fit filter", "K", "r_database"]
    (args.out / "fits.md").write_text(
        markdown(header, fits(args.results, args.before, chosen))
    )
    (args.out / "summary.txt").write_text(summarize(rows, moved, readings))


if __name__ == "__main__":
    main()
