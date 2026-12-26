#!/usr/bin/env python3
"""Tables on how much the E-value fit moves with the proteins drawn for it.

    python fit_stability_table.py fits    --setting NAME=DIR [--setting ...] > fits.tsv
    python fit_stability_table.py warned  --setting NAME=DIR [--setting ...] > warned.tsv
    python fit_stability_table.py seeds   --setting NAME=DIR [--setting ...] > seeds.tsv
    python fit_stability_table.py checks  --setting NAME=DIR [--setting ...] > checks.tsv
    python fit_stability_table.py compare --setting NAME=BEFORE_DIR --after AFTER_DIR > compare.tsv

fits: one row per kmerseek setting, database and --ka-seed, from the index logs and fit CSVs
that fit_stability.sbatch writes. warned: how many of those seeds warned that the halves
disagree, and for how many there was no verdict. seeds: how far apart the E-values of the four
full fits are, which is what the warning should tell a user about. checks and compare
read the .tsv files of run_checks.sbatch: pairs found over pairs expected for each kind of
query, for one binary or for two side by side. checks marks every row as the option in use,
because the warning is the only option. --markdown writes a Markdown table.
"""

import argparse
import csv
import math
import re
import sys
from pathlib import Path

DATABASES = {"ecoli": "E. coli", "yeast": "yeast", "ecoli.random_db": "random E. coli"}
SEEDS = (1, 2, 3, 4)
FIT = r"K (?P<k_{0}>\S+), r_database (?P<r_{0}>[\d.]+)"
HALVES = re.compile(
    rf"half A (?:{FIT.format('a')}|no fit); half B (?:{FIT.format('b')}|no fit)"
    r"(?:; E-value of A over B (?P<ratio>\S+) at x (?P<x>\S+), r_database gap (?P<gap>\S+))?"
    r"; halves_disagree (?P<verdict>not_computed|yes|no)"
)
FIT_COLUMNS = (
    "setting",
    "database",
    "seed",
    "calibration",
    "K",
    "r_database",
    "K_A",
    "r_A",
    "K_B",
    "r_B",
    "ratio",
    "slope gap",
    "warning",
)
# Query kind, and the file run_checks.sbatch writes for it, by database.
KINDS = {
    "ecoli": {
        "shuffled": "yeast.sub8.shuffled.on.ecoli.tsv",
        "random on random database": "ecoli.sub8.random.on.ecoli.random_db.tsv",
        "reversed real": "yeast.sub8.reversed.on.ecoli.tsv",
        "real unannotated": "yeast.sub8.on.ecoli.classes.tsv",
    },
    "yeast": {
        "shuffled": "ecoli.sub8.shuffled.on.yeast.tsv",
        "random on random database": "ecoli.sub8.random.on.yeast.random_db.tsv",
        "reversed real": "ecoli.sub8.reversed.on.yeast.tsv",
        "real unannotated": "ecoli.sub8.on.yeast.classes.tsv",
    },
}


def parse_halves(log):
    """The half-fits line of an index log, as a dict of its values; None without one."""
    found = HALVES.search(log)
    return found.groupdict() if found else None


def fit_row(setting, database, seed, folder):
    """One row of the fits table."""
    base = Path(folder) / f"{database}.seed{seed}"
    log = Path(f"{base}.index.log").read_text()
    halves = parse_halves(log) or {"verdict": "not_computed"}
    csv_path = Path(f"{base}.fit.csv")
    fit = {}
    if csv_path.exists():
        with open(csv_path, newline="") as f:
            fit = next(csv.DictReader(f))
    warned = "WARNING: the two half-fits disagree" in log
    if warned != (halves["verdict"] == "yes"):
        raise ValueError(f"{base}: the warning and halves_disagree do not match")

    def number(value, places):
        return f"{float(value):{places}}" if value else ""

    return (
        setting,
        DATABASES[database],
        seed,
        "fitted line" if fit else "no fit",
        number(fit.get("k"), ".3g"),
        number(fit.get("r_database"), ".3f"),
        number(halves.get("k_a"), ".3g"),
        number(halves.get("r_a"), ".3f"),
        number(halves.get("k_b"), ".3g"),
        number(halves.get("r_b"), ".3f"),
        number(halves.get("ratio"), ".3g"),
        number(halves.get("gap"), ".3f"),
        halves["verdict"].replace("_", " "),
    )


def fits(settings):
    return [
        fit_row(name, database, seed, folder)
        for name, folder in settings
        for database in DATABASES
        for seed in SEEDS
    ]


def warned(rows):
    """Seeds that warned, for each setting and database, in the order of `rows`."""
    counts = {}
    for row in rows:
        verdicts = counts.setdefault(row[:2], [])
        verdicts.append(row[-1])
    return [
        (*key, f"fired in {v.count('yes')} of {len(v)} seeds", v.count("not computed"))
        for key, v in counts.items()
    ]


def times_apart(fits, x):
    """Highest over lowest E-value that `fits`, (K, r_database) pairs, give to a score x."""
    values = [k * math.exp(-r * x) for k, r in fits]
    return max(values) / min(values)


def seeds(settings):
    """How far the E-values of the four seeds' full fits are apart, by setting and database.

    Read at the score where the four fits give E = 1 on average, and ln(1000) / mean
    r_database higher, where they give about E = 0.001.
    """
    rows = []
    for name, folder in settings:
        for database, label in DATABASES.items():
            fits, scores, warnings = [], [], 0
            for seed in SEEDS:
                base = Path(folder) / f"{database}.seed{seed}"
                with open(f"{base}.fit.csv", newline="") as f:
                    fit = next(csv.DictReader(f))
                fits.append((float(fit["k"]), float(fit["r_database"])))
                halves = parse_halves(Path(f"{base}.index.log").read_text())
                scores.append(float(halves["x"]))
                warnings += halves["verdict"] == "yes"
            slopes = [r for _, r in fits]
            x = sum(scores) / len(scores)
            further = x + math.log(1000) * len(slopes) / sum(slopes)
            rows.append(
                (name, label, f"{min(slopes):.3f}", f"{max(slopes):.3f}")
                + tuple(f"{times_apart(fits, at):.3g}" for at in (x, further))
                + (warnings,)
            )
    return rows


def check_rows(folder, database):
    """(kind, cutoff, group, queries, pairs, found over expected) of one run_checks folder."""
    for kind, name in KINDS[database].items():
        wanted = "unannotated" if name.endswith("classes.tsv") else "all"
        with open(Path(folder) / name, newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                if row["class"] == wanted:
                    yield (
                        kind,
                        f"{float(row['cutoff']):g}",
                        row["group"],
                        int(row["queries"]),
                        int(row["pairs"]),
                        float(row["found_over_expected"]),
                    )


def checks(settings):
    return [
        (name, "warning on", DATABASES[database], *row[:3], f"{row[5]:.2f}", "yes")
        for name, folder in settings
        for database in KINDS
        for row in check_rows(folder, database)
        if row[0] in ("shuffled", "random on random database")
    ]


def closer_to_1(before, after):
    if math.isnan(before) or math.isnan(after):
        return ""
    if before == after:
        return "same"
    return "yes" if abs(after - 1) < abs(before - 1) else "no"


def compare(setting, before, after):
    rows = []
    for database in KINDS:
        pairs = zip(
            check_rows(before, database), check_rows(after, database), strict=True
        )
        for old, new in pairs:
            if old[:4] != new[:4]:
                raise ValueError(f"rows do not line up: {old} and {new}")
            verdict = closer_to_1(old[5], new[5])
            rows.append(
                (setting, DATABASES[database], *old[:5], f"{old[5]:.2f}")
                + (new[4], f"{new[5]:.2f}", verdict)
            )
    return rows


COMPARE_COLUMNS = (
    "setting",
    "database",
    "query kind",
    "cutoff",
    "group",
    "queries",
    "pairs before",
    "found over expected before",
    "pairs after",
    "found over expected after",
    "closer to 1",
)
SEED_COLUMNS = (
    "setting",
    "database",
    "lowest r_database",
    "highest r_database",
    "times apart at E = 1",
    "times apart at E = 0.001",
    "seeds that warned",
)
CHECK_COLUMNS = (
    "alphabet",
    "option",
    "database",
    "query kind",
    "cutoff",
    "group",
    "found over expected",
    "chosen",
)


def write(columns, rows, markdown):
    if markdown:
        print("|" + "|".join(columns) + "|")
        print("|" + "---|" * len(columns))
        for row in rows:
            print("|" + "|".join(map(str, row)) + "|")
        return
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(columns)
    writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    tables = ("fits", "warned", "seeds", "checks", "compare")
    parser.add_argument("table", choices=tables)
    parser.add_argument("--setting", action="append", required=True, metavar="NAME=DIR")
    parser.add_argument("--after", metavar="DIR")
    parser.add_argument("--markdown", action="store_true")
    args = parser.parse_args()
    settings = [s.split("=", 1) for s in args.setting]
    if args.after and args.table != "compare":
        parser.error("--after goes with compare")
    if args.table == "fits":
        write(FIT_COLUMNS, fits(settings), args.markdown)
    elif args.table == "warned":
        columns = ("setting", "database", "warning", "seeds not computed")
        write(columns, warned(fits(settings)), args.markdown)
    elif args.table == "seeds":
        write(SEED_COLUMNS, seeds(settings), args.markdown)
    elif args.table == "checks":
        write(CHECK_COLUMNS, checks(settings), args.markdown)
    elif not args.after or len(settings) != 1:
        parser.error("compare takes one --setting and --after")
    else:
        write(COMPARE_COLUMNS, compare(*settings[0], args.after), args.markdown)


if __name__ == "__main__":
    main()
