#!/usr/bin/env python3
"""Tables 4 and 5: --scaled and k=5, and the closed form without and with its whole-score factor.

    python make_correction_tables.py --root ROOT --scaled SCALED --k5 K5 \\
        --out docs/validation/closed_form_k

ROOT is the folder make_tables.py takes. SCALED holds one sSCALED.OPTION.mMIN_SHARED_KMERS folder
per protein20 k=5 search on E. coli, K5 is laid out as ROOT with massspec18 at k=5. All were
written by run_checks.sbatch (README.md has the commands). Table 5 also reads the tables without the
factor that it writes beside the others: NAME.uncorrected.tsv, or NAME.uncorrected.classes.tsv beside
NAME.classes.tsv. Stops, and writes nothing, when a table is missing. SCALED has no random database,
so table 4 has no "random on random" rows for it.
"""

import argparse
import re
from pathlib import Path

from make_tables import CUTOFFS, GROUPS, KINDS, ksize_of, place, read, write

# The alphabets whose constants are the closed form by default.
CLOSED_FORM = ("protein20", "massspec18", "uniprot18", "hsdm17", "wass14", "mmseqs12")
GROUP_COLUMNS = "database query_kind cutoff group queries pairs found_over_expected".split()


def uncorrected(name):
    """The file of the uncorrected readings that belong to the table `name`."""
    return re.sub(r"(\.classes)?\.tsv$", r".uncorrected\1.tsv", name)


def read_table(folder, name, wanted):
    if not (folder / name).exists():
        raise SystemExit(f"{folder / name} is missing")
    return read(folder, name, wanted)


def readings(folder, db, random_db=True):
    """(query kind, file, class, cutoff, group, reading) of each table of a run on `db`.

    random_db=False: the run did not search the random database."""
    for kind, name, wanted in KINDS[db]:
        if random_db or ".random_db." not in name:
            table = read_table(folder, name, wanted)
            for cutoff in CUTOFFS:
                for group in GROUPS:
                    yield kind, name, wanted, cutoff, group, table[cutoff, group]


def scaled_and_k5(scaled, k5):
    runs = [
        (("protein20", 5, s, m, option), "ecoli", scaled / f"s{s}.{option}.m{m}", False)
        for s in (1, 5, 10) for m in (1, 2) for option in ("fitted", "closed-form")
    ] + [
        (("massspec18", 5, 1, 2, option), db, k5 / db / f"massspec18.{option}", True)
        for option in ("fitted", "closed-form") for db in KINDS
    ]  # fmt: skip
    for lead, db, folder, random_db in runs:
        for kind, _, _, cutoff, group, got in readings(folder, db, random_db):
            yield (*lead, db, kind, cutoff, group, *got)


def correction(root):
    for alphabet in sorted(CLOSED_FORM, key=place):
        for db in KINDS:
            folder = root / db / f"{alphabet}.closed-form"
            for kind, name, wanted, cutoff, group, with_factor in readings(folder, db):
                queries, *without = read_table(folder, uncorrected(name), wanted)[cutoff, group]
                yield (alphabet, ksize_of(alphabet), db, kind, cutoff, group, queries, *without,
                       *with_factor[1:])  # fmt: skip


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for folder in ("--root", "--scaled", "--k5", "--out"):
        parser.add_argument(folder, type=Path, required=True)
    args = parser.parse_args()
    table4 = list(scaled_and_k5(args.scaled, args.k5))
    table5 = list(correction(args.root))
    write(
        args.out / "table4_scaled_and_k5.tsv",
        ["alphabet", "k", "scaled", "min_shared_kmers", "option", *GROUP_COLUMNS],
        table4,
    )
    write(
        args.out / "table5_whole_number_correction.tsv",
        ["alphabet", "k", *GROUP_COLUMNS, "pairs_corrected", "found_over_expected_corrected"],
        table5,
    )
    print(f"table 4: {len(table4)} rows; table 5: {len(table5)} rows")


if __name__ == "__main__":
    main()
