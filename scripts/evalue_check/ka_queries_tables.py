#!/usr/bin/env python3
"""Compare E-values fitted on 200 database proteins with those fitted on 1,000.

    python ka_queries_tables.py RESULTS --out DIR [--databases ecoli ecoli.random_db]

RESULTS holds one folder per run, ALPHABET.kK.qN.sD: N fitted proteins (--ka-queries), draw D
(--ka-seed), as run_checks.sbatch wrote it. A reading is chance pairs found divided by pairs
promised, over all query lengths, for one search and one E-value cutoff; 1 is right.
Writes DIR/readings.tsv, one row per reading with its draws, and DIR/fits.tsv, the line of each
run and the scores it was fitted to. Prints the three checks of docs/validation/ka_queries/README.md for each alphabet.
"""

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path
from statistics import mean, median

from alphabet_order import rank
from min_shared_kmers_tables import ALL_LENGTHS, DATABASES, read, searches

RUN = re.compile(r"(?P<alphabet>\w+)\.k(?P<k>\d+)\.q(?P<n>\d+)\.s(?P<draw>\d+)")
SIZES = (200, 1000)
FITTED = re.compile(r"; r_database ([\d.]+) per nat.*?, K ([\d.]+), fit on x ([\d.]+)\.\.([\d.]+)")
LIMIT = 1.25
MAX_DRIFT = 0.05


def collect(results, databases):
    """{(alphabet, k): {(database, search, cutoff): {(proteins, draw): reading}}}"""
    out = defaultdict(lambda: defaultdict(dict))
    for folder in sorted(Path(results).iterdir()):
        run = RUN.fullmatch(folder.name)
        if not run:
            continue
        for database in databases:
            if (folder / f"{database}.no_fit").exists():
                raise ValueError(f"{folder}: no fit was stored for {database}")
            for label, name, pair_class in searches(database):
                table = read(folder / f"{name}.tsv", pair_class)
                for (cutoff, group), row in table.items():
                    if group == ALL_LENGTHS:
                        key = (database, label, cutoff)
                        which = (int(run["n"]), int(run["draw"]))
                        # From the counts: the file rounds the ratio.
                        out[run["alphabet"], int(run["k"])][key][which] = row[1] / row[2]
    return dict(sorted(out.items(), key=lambda item: (rank(item[0][0]), item[0][1])))


def draws(reading, size):
    return [value for (n, _), value in sorted(reading.items()) if n == size]


def spread(values):
    return max(values) - min(values)


def checks(readings):
    """The numbers behind the three checks, for one alphabet."""
    for key, reading in readings.items():
        counts = [len(draws(reading, size)) for size in SIZES]
        if counts[0] != counts[1] or counts[0] < 2:
            raise ValueError(f"{key}: {counts} draws of {SIZES} proteins")
    out = {}
    for size in SIZES:
        per_reading = [draws(r, size) for r in readings.values()]
        out[size] = {
            "median_spread": median(spread(v) for v in per_reading),
            "distance": mean(abs(x - 1) for v in per_reading for x in v),
            "readings": len(per_reading),
        }
    few, many = (out[size] for size in SIZES)
    out["closer_together"] = many["median_spread"] < few["median_spread"]
    out["not_further_from_1"] = many["distance"] - few["distance"] <= MAX_DRIFT
    out["newly_above"] = [
        key
        for key, r in readings.items()
        if mean(draws(r, SIZES[0])) <= LIMIT < mean(draws(r, SIZES[1]))
    ]
    return out


def write_readings(collected, path):
    with open(path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["alphabet", "k", "database", "queries", "cutoff", "fitted_proteins",
                         "draws", "mean", "spread"])  # fmt: skip
        for (alphabet, k), readings in collected.items():
            for (database, label, cutoff), reading in readings.items():
                for size in SIZES:
                    v = draws(reading, size)
                    if v:
                        writer.writerow([alphabet, k, DATABASES[database], label, cutoff, size,
                                         " ".join(f"{x:.4f}" for x in v), f"{mean(v):.4f}",
                                         f"{spread(v):.4f}"])  # fmt: skip


def fits(results, databases):
    """(alphabet, k, database, proteins, draw, r_database, K, lowest score, highest score)"""
    rows = []
    for folder in Path(results).iterdir():
        run = RUN.fullmatch(folder.name)
        if run:
            for database in databases:
                line = FITTED.search((folder / f"{database}.index.log").read_text())
                if not line:
                    raise ValueError(f"{folder}: no fitted line in {database}.index.log")
                rows.append((run["alphabet"], int(run["k"]), DATABASES[database], int(run["n"]),
                             int(run["draw"]), *line.groups()))  # fmt: skip
    return sorted(rows, key=lambda row: (rank(row[0]), *row[1:5]))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results")
    parser.add_argument("--out", required=True)
    parser.add_argument("--databases", nargs="+", default=["ecoli", "ecoli.random_db"],
                        choices=list(DATABASES))  # fmt: skip
    args = parser.parse_args()
    collected = collect(args.results, args.databases)
    Path(args.out).mkdir(parents=True, exist_ok=True)
    write_readings(collected, Path(args.out) / "readings.tsv")
    with open(Path(args.out) / "fits.tsv", "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["alphabet", "k", "database", "fitted_proteins", "draw", "r_database", "K",
                         "lowest_score", "highest_score"])  # fmt: skip
        writer.writerows(fits(args.results, args.databases))
    print("| alphabet, k | readings | median spread, 200 | 1,000 | mean distance from 1, 200 "
          "| 1,000 | closer together | not further from 1 | newly above 1.25 |")  # fmt: skip
    print("|---|---|---|---|---|---|---|---|---|")
    for (alphabet, k), readings in collected.items():
        c = checks(readings)
        few, many = c[200], c[1000]
        print(f"| `{alphabet}`, {k} | {few['readings']} | {few['median_spread']:.3f} "
              f"| {many['median_spread']:.3f} | {few['distance']:.3f} | {many['distance']:.3f} "
              f"| {'yes' if c['closer_together'] else 'no'} "
              f"| {'yes' if c['not_further_from_1'] else 'no'} "
              f"| {len(c['newly_above'])} |")  # fmt: skip


if __name__ == "__main__":
    main()
