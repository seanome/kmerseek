#!/usr/bin/env python3
"""Compare E-values fitted on 200 database proteins with those fitted on 1,000.

    python scripts/evalue_check/ka_queries_tables.py RESULTS --out DIR \
        [--databases ecoli ecoli.random_db]

RESULTS holds one folder per run, ALPHABET.kK.qN.sD: N fitted proteins (--ka-queries), draw D
(--ka-seed), as run_checks.sbatch wrote it. A reading is chance pairs found divided by pairs
promised, over all query lengths, for one search and one E-value cutoff; 1 is right.
Writes into DIR, only when every run is there and is what its name says:
  readings.tsv  one row per reading and number of fitted proteins, with its three draws
  fits.tsv      K, r_database, the scores the line was fitted to and which pairs were counted
Prints three tables of docs/validation/ka_queries/README.md: the three checks, the mean distance
from 1 for parts of the readings, and the same for each draw.
"""

import argparse
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path
from statistics import mean, median

from alphabet_order import rank
from min_shared_kmers_tables import ALL_LENGTHS, DATABASES, markdown, read, searches

RUN = re.compile(r"(?P<alphabet>\w+)\.k(?P<k>\d+)\.q(?P<n>\d+)\.s(?P<draw>\d+)")
FITTED = re.compile(r"fit on x [\d.]+\.\.[\d.]+(?:, relatives from x ([\d.]+))?, rms ")
SIZES = (200, 1000)
DRAWS = (1, 2, 3)
CUTOFFS = (10, 1, 0.1)
LIMIT = 1.25
MAX_DRIFT = 0.05


def runs(results):
    """{(alphabet, k, fitted proteins, draw): folder}, refusing a folder that is no such run."""
    out = {}
    for folder in sorted(p for p in Path(results).iterdir() if p.is_dir()):
        run = RUN.fullmatch(folder.name)
        if not run or int(run["n"]) not in SIZES or int(run["draw"]) not in DRAWS:
            raise ValueError(
                f"{folder}: not ALPHABET.kK.qN.sD with N in {SIZES} and D in {DRAWS}"
            )
        out[run["alphabet"], int(run["k"]), int(run["n"]), int(run["draw"])] = folder
    for alphabet, k in {key[:2] for key in out}:
        for size in SIZES:
            have = [d for d in DRAWS if (alphabet, k, size, d) in out]
            if have != list(DRAWS):
                raise ValueError(f"{alphabet}, k = {k}, {size} proteins: only draws {have}")
    return dict(sorted(out.items(), key=lambda item: (rank(item[0][0]), item[0][1:])))


def check_settings(folder, database, alphabet, k, size, draw):
    """The folder's name must say what was run, with a default search.

    Returns the checksum of the binary and the commit of the scripts that counted the pairs.
    """
    text = (folder / f"{database}.settings.txt").read_text()
    said = dict(line.split("=", 1) for line in text.splitlines())
    asked = {
        "ALPHABET": alphabet,
        "KSIZE": str(k),
        "INDEX_ARGS": f"--ka-queries {size} --ka-seed {draw}",
        "SEARCH_ARGS": "",
        "DATABASE": database,
    }
    for name, value in asked.items():
        if said[name] != value:
            raise ValueError(f"{folder}: {database} ran with {name}={said[name]}, not {value}")
    return said["sha256"], said["scripts"]


def fit_row(folder, database, size):
    """One stored fit, as the last six columns of fits.tsv."""
    if (folder / f"{database}.no_fit").exists():
        raise ValueError(f"{folder}: no fit was stored for {database}")
    with open(folder / f"{database}.fit.csv", newline="") as f:
        bins = [row for row in csv.DictReader(f) if row["in_fit"] == "true"]
    if not bins:
        raise ValueError(f"{folder}: {database}.fit.csv has no bin in the fit")
    if int(bins[0]["n_queries"]) != size:
        raise ValueError(f"{folder}: {database} was fitted on {bins[0]['n_queries']} proteins")
    fitted = FITTED.search((folder / f"{database}.index.log").read_text())
    if not fitted:
        raise ValueError(f"{folder}: {database}.index.log does not say which scores were fitted")
    return (
        f"{float(bins[0]['r_database']):.3f}",
        f"{float(bins[0]['k']):.3g}",
        float(bins[0]["x"]),
        float(bins[-1]["x"]) + float(bins[-1]["bin_width"]),
        float(fitted[1]) if fitted[1] else "not found",
        int(bins[0]["min_shared_kmers"]),
    )


def fits(found, databases):
    """One row per run and database, for fits.tsv."""
    rows, made_with = [], set()
    for (alphabet, k, size, draw), folder in found.items():
        for database in databases:
            made_with.add(check_settings(folder, database, alphabet, k, size, draw))
            row = fit_row(folder, database, size)
            rows.append((alphabet, k, DATABASES[database], size, draw, *row))
    if len(made_with) > 1:
        raise ValueError(f"the runs used different kmerseek binaries or scripts: {made_with}")
    return sorted(rows, key=lambda row: (rank(row[0]), *row[1:5]))


def reading_keys(databases):
    """Every (database, search, cutoff) that a complete set of runs holds."""
    return {(d, label, c) for d in databases for label, *_ in searches(d) for c in CUTOFFS}


def collect(found, databases):
    """{(alphabet, k): {(database, search, cutoff): {(proteins, draw): counts}}}, where counts is
    (queries, pairs found, pairs promised)."""
    out = defaultdict(lambda: defaultdict(dict))
    for (alphabet, k, size, draw), folder in found.items():
        for database in databases:
            for label, name, pair_class in searches(database):
                table = read(folder / f"{name}.tsv", pair_class)
                for (cutoff, group), (queries, pairs, promised, _) in table.items():
                    if group == ALL_LENGTHS:
                        key = (database, label, cutoff)
                        out[alphabet, k][key][size, draw] = (queries, pairs, promised)
    for setting in {(alphabet, k) for alphabet, k, *_ in found}:
        for key in reading_keys(databases):
            counts = out[setting][key]
            if len(counts) != len(SIZES) * len(DRAWS):
                raise ValueError(f"{setting} {key}: not every run has this row")
            if min(promised for _, _, promised in counts.values()) <= 0:
                raise ValueError(f"{setting} {key}: no pairs are promised")
            if len({(queries, promised) for queries, _, promised in counts.values()}) > 1:
                raise ValueError(f"{setting} {key}: the runs searched different queries")
    return {setting: dict(readings) for setting, readings in out.items()}


def ratios(counts):
    # From the counts: the file rounds the ratio.
    return {which: pairs / promised for which, (_, pairs, promised) in counts.items()}


def draws(reading, size):
    return [reading[size, draw] for draw in DRAWS]


def spread(values):
    return max(values) - min(values)


def distance(readings, size):
    """Mean distance from 1 over all readings and draws."""
    return mean(abs(x - 1) for r in readings for x in draws(r, size))


def checks(readings):
    """The numbers behind the three checks, for one alphabet: {name: {(proteins, draw): ratio}}."""
    out = {
        size: {
            "median_spread": median(spread(draws(r, size)) for r in readings.values()),
            "distance": distance(readings.values(), size),
        }
        for size in SIZES
    }
    few, many = (out[size] for size in SIZES)
    out["closer_together"] = many["median_spread"] < few["median_spread"]
    # 0.9 to 0.85 is a growth of 0.05, but not to the last bit.
    out["not_further_from_1"] = many["distance"] - few["distance"] <= MAX_DRIFT + 1e-9
    out["newly_above"] = [
        key
        for key, r in readings.items()
        if mean(draws(r, SIZES[0])) <= LIMIT < mean(draws(r, SIZES[1]))
    ]
    return out


def checks_table(by_setting, databases):
    """The answers to the plan's three checks. Its third asks that nothing goes newly above 1.25."""
    species = DATABASES[databases[0]] + (" with random" if len(databases) > 1 else "")
    header = ["alphabet, k", "database", "readings"]
    for name in ("median spread", "mean distance from 1"):
        header += [f"{name}, {size:,} proteins" for size in SIZES]
    header += ["checks 1, 2, 3"]
    rows = []
    for (alphabet, k), readings in by_setting.items():
        c = checks(readings)
        numbers = [f"{c[s][n]:.3f}" for n in ("median_spread", "distance") for s in SIZES]
        passed = c["closer_together"], c["not_further_from_1"], not c["newly_above"]
        answers = ", ".join("yes" if answer else "**no**" for answer in passed)
        rows.append((f"`{alphabet}`, {k}", species, len(readings), *numbers, answers))
    return markdown(header, rows)


def parts_table(by_setting):
    """Mean distance from 1, 200 → 1,000, for parts of the readings (database, search, cutoff)."""
    parts = {
        "species itself": lambda key: not key[0].endswith(".random_db"),
        "random copy": lambda key: key[0].endswith(".random_db"),
        "shuffled and random queries": lambda key: key[1].startswith(("shuffled", "random")),
        "E ≤ 10": lambda key: key[2] == 10,
        "E ≤ 1": lambda key: key[2] == 1,
        "E ≤ 0.1": lambda key: key[2] == 0.1,
    }
    rows = []
    for (alphabet, k), readings in by_setting.items():
        row = [f"`{alphabet}`, {k}"]
        for keep in parts.values():
            some = [r for key, r in readings.items() if keep(key)]
            row.append(" → ".join(f"{distance(some, s):.3f}" for s in SIZES) if some else "none")
        rows.append(row)
    return markdown(["alphabet, k", *parts], rows)


def draws_table(by_setting):
    """Mean distance from 1 of each draw."""
    rows = []
    for (alphabet, k), readings in by_setting.items():
        row = [f"`{alphabet}`, {k}"]
        for size in SIZES:
            of_draw = [mean(abs(r[size, d] - 1) for r in readings.values()) for d in DRAWS]
            row.append(", ".join(f"{x:.3f}" for x in of_draw))
        rows.append(row)
    return markdown(["alphabet, k", *(f"{s:,} proteins, draws 1, 2, 3" for s in SIZES)], rows)


def reading_rows(collected):
    for (alphabet, k), readings in collected.items():
        for (database, label, cutoff), counts in readings.items():
            for size in SIZES:
                v = draws(ratios(counts), size)
                queries, _, promised = counts[size, DRAWS[0]]
                found = " ".join(str(pairs) for _, pairs, _ in draws(counts, size))
                yield [alphabet, k, DATABASES[database], label, cutoff, size, queries, promised,
                       found, " ".join(f"{x:.4f}" for x in v), f"{mean(v):.4f}",
                       f"{spread(v):.4f}"]  # fmt: skip


def write_tsv(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--databases", nargs="+", default=["ecoli", "ecoli.random_db"],
                        choices=list(DATABASES))  # fmt: skip
    args = parser.parse_args()
    args.databases = list(dict.fromkeys(args.databases))
    sys.stdout.reconfigure(encoding="utf-8")
    found = runs(args.results)
    if not found:
        sys.exit(f"{args.results} holds no results; {args.out} is left as it was")
    # Everything is read and checked before a table is replaced.
    fit_rows = fits(found, args.databases)
    collected = collect(found, args.databases)
    by_setting = {
        setting: {key: ratios(counts) for key, counts in readings.items()}
        for setting, readings in collected.items()
    }
    tables = [checks_table(by_setting, args.databases), parts_table(by_setting)]
    tables.append(draws_table(by_setting))

    args.out.mkdir(parents=True, exist_ok=True)
    write_tsv(
        args.out / "readings.tsv",
        "alphabet k database queries cutoff fitted_proteins n_queries promised found draws mean "
        "spread",
        reading_rows(collected),
    )
    write_tsv(
        args.out / "fits.tsv",
        "alphabet k database fitted_proteins draw r_database K lowest_score highest_score "
        "relatives_from pairs_share_at_least",
        fit_rows,
    )
    print("\n".join(tables), end="")


if __name__ == "__main__":
    main()
