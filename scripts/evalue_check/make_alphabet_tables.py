#!/usr/bin/env python3
"""Tables 2 and 3: which way each alphabet gets its constants, and the control on random proteins.

    python make_alphabet_tables.py --auto AUTO/alphabets.tsv --default DEFAULT/alphabets.tsv \\
        --control CONTROL_A CONTROL_B --out docs/validation/closed_form_k

AUTO and DEFAULT are the OUT folders of list_alphabets.sh, run with
INDEX_ARGS="--ka-constants auto" and without. CONTROL_* are the OUT folders of
closed_form_control.sbatch. In table 3 `pass` is yes when all three ratios lie in 1 / LIMIT to
LIMIT, 0.8 to 1.25.
"""

import argparse
import csv
from pathlib import Path

from make_tables import LIMIT, write

DATABASES = {"ecoli": "E. coli", "yeast": "yeast"}


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def ways(auto, default):
    """One row per alphabet and database, from the two listings."""
    chosen = {(r["alphabet"], r["database"]): r["path"] for r in default}
    return [
        (r["alphabet"], r["ksize"], DATABASES[r["database"]], r["u"], r["lambda_database"],
         r["n_raw_scores"], r["path"], chosen[r["alphabet"], r["database"]])
        for r in auto
    ]  # fmt: skip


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
        out.append((alphabet, ksize, rows[0]["raw_score"], *(r["ratio"] for r in rows),
                    "yes" if passes(ratios) else "no", chosen))  # fmt: skip
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--auto", type=Path, required=True)
    parser.add_argument("--default", type=Path, required=True)
    parser.add_argument("--control", type=Path, nargs="+", required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    table2 = ways(read_tsv(args.auto), read_tsv(args.default))
    write(
        args.out / "table2_alphabets.tsv",
        "alphabet k database u lambda_database N_scores path_under_auto path_chosen".split(),
        table2,
    )
    table3 = controls(args.control, table2)
    write(
        args.out / "table3_control.tsv",
        "alphabet k S0 ratio_S0 ratio_S0_plus_1 ratio_S0_plus_2 pass chosen".split(),
        table3,
    )
    print(f"table 2: {len(table2)} rows; table 3: {len(table3)} rows")


if __name__ == "__main__":
    main()
