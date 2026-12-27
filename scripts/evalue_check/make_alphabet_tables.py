#!/usr/bin/env python3
"""Tables 2 and 3: which way each alphabet gets its constants, and the control on random proteins.

    python make_alphabet_tables.py --auto AUTO/alphabets.tsv --default DEFAULT/alphabets.tsv \\
        --control CONTROL_A CONTROL_B --out docs/validation/closed_form_k

AUTO and DEFAULT are the OUT folders of list_alphabets.sh, run with
INDEX_ARGS="--ka-constants auto" and without. CONTROL_* are the OUT folders of
closed_form_control.sbatch. In table 3 `pass` is yes when all three ratios lie in 1 / LIMIT to
LIMIT, 0.8 to 1.25, however few pairs a ratio rests on: pairs_* says how many. An alphabet of alphabets.tsv that no listing holds is "not run" in table 2.
--control-more takes folders made with QUERIES=ecoli.random_x3.fasta and writes them to
table3_control_more_queries.tsv. Without it that table is left alone.
"""

import argparse
import csv
from pathlib import Path

from make_tables import LIMIT, place, write

DATABASES = {"ecoli": "E. coli", "yeast": "yeast"}


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def ways(auto, default):
    """One row per alphabet and database, from the two listings."""
    chosen = {(r["alphabet"], r["database"]): r["path"] for r in default}
    rows = [
        (r["alphabet"], r["ksize"], DATABASES[r["database"]], r["u"], r["lambda_database"],
         r["n_raw_scores"], r["path"], chosen[r["alphabet"], r["database"]])
        for r in auto
    ]  # fmt: skip
    with open(Path(__file__).with_name("alphabets.tsv")) as f:
        sizes = [line.split() for line in f]
    missing = [s for s in sizes if s[0] not in {r[0] for r in rows}]
    rows += [(*size, db, *["not run"] * 5) for size in missing for db in DATABASES.values()]
    return sorted(rows, key=lambda r: place(r[0]))


def passes(ratios):
    return all(1 / LIMIT <= ratio <= LIMIT for ratio in ratios)


def controls(folders, ways_rows):
    """One row per alphabet with a control, in the order of table 2."""
    files = {p.name.split(".")[0]: p for d in folders for p in d.glob("*.control.tsv")}
    out = []
    for alphabet, ksize, database, *_, chosen in ways_rows:
        if database != DATABASES["ecoli"] or alphabet not in files:
            continue
        rows = read_tsv(files[alphabet])
        ratios = [float(r["ratio"]) for r in rows]
        out.append((alphabet, ksize, rows[0]["raw_score"], *(r["pairs"] for r in rows),
                    *(r["ratio"] for r in rows),
                    "yes" if passes(ratios) else "no", chosen))  # fmt: skip
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--auto", type=Path, nargs="+", required=True)
    parser.add_argument("--default", type=Path, nargs="+", required=True)
    parser.add_argument("--control", type=Path, nargs="+", required=True)
    parser.add_argument("--control-more", type=Path, nargs="+", default=[])
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    for folder in args.control + args.control_more:
        if not any(folder.glob("*.control.tsv")):
            parser.error(f"{folder} holds no *.control.tsv")
    table2 = ways(*([r for p in paths for r in read_tsv(p)] for paths in (args.auto, args.default)))
    write(
        args.out / "table2_alphabets.tsv",
        "alphabet k database u lambda_database N_scores path_under_auto path_chosen".split(),
        table2,
    )
    print(f"table 2: {len(table2)} rows")
    named = {"table3_control": args.control}
    if args.control_more:
        named["table3_control_more_queries"] = args.control_more
    for name, folders in named.items():
        table3 = controls(folders, table2)
        write(
            args.out / f"{name}.tsv",
            "alphabet k S0 pairs_S0 pairs_S0_plus_1 pairs_S0_plus_2 "
            "ratio_S0 ratio_S0_plus_1 ratio_S0_plus_2 pass chosen".split(),
            table3,
        )
        print(f"{name}: {len(table3)} rows")


if __name__ == "__main__":
    main()
