#!/usr/bin/env python3
"""Tables 4 and 5: --scaled and k=5, and the closed form without and with its whole-score factor.

    python make_correction_tables.py --root ROOT --scaled SCALED --k5 K5 \\
        --out docs/validation/closed_form_k

ROOT is the folder make_tables.py takes. SCALED holds one sSCALED.OPTION.mMIN_SHARED_KMERS folder
per protein20 k=5 search on E. coli, K5 is laid out as ROOT with massspec18 at k=5. All were
written by run_checks.sbatch. Table 5 also needs, beside each table of a closed-form folder of
ROOT, the readings of the same hits from `found_over_expected.py --uncorrected`:
NAME.uncorrected.tsv, or NAME.uncorrected.classes.tsv beside NAME.classes.tsv.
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


def readings(folder, db):
    """(query kind, file, class, cutoff, group, reading) of each table that `folder` holds."""
    for kind, name, wanted in KINDS[db]:
        if (folder / name).exists():
            table = read(folder, name, wanted)
            for cutoff in CUTOFFS:
                for group in GROUPS:
                    yield kind, name, wanted, cutoff, group, table[cutoff, group]


def scaled_and_k5(scaled, k5):
    runs = [
        (("protein20", 5, s, m, option), "ecoli", scaled / f"s{s}.{option}.m{m}")
        for s in (1, 5, 10) for m in (1, 2) for option in ("fitted", "closed-form")
    ] + [
        (("massspec18", 5, 1, 2, option), db, k5 / db / f"massspec18.{option}")
        for option in ("fitted", "closed-form") for db in KINDS
    ]  # fmt: skip
    for lead, db, folder in runs:
        rows = [(*lead, db, kind, c, g, *got) for kind, _, _, c, g, got in readings(folder, db)]
        if not rows:
            raise SystemExit(f"{folder} holds no table")
        yield from rows


def correction(root):
    for alphabet in sorted(CLOSED_FORM, key=place):
        for db in KINDS:
            folder = root / db / f"{alphabet}.closed-form"
            for kind, name, wanted, cutoff, group, with_factor in readings(folder, db):
                queries, *without = read(folder, uncorrected(name), wanted)[cutoff, group]
                yield (alphabet, ksize_of(alphabet), db, kind, cutoff, group, queries, *without,
                       *with_factor[1:])  # fmt: skip


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for folder in ("--root", "--scaled", "--k5", "--out"):
        parser.add_argument(folder, type=Path, required=True)
    args = parser.parse_args()
    table4 = list(scaled_and_k5(args.scaled, args.k5))
    write(
        args.out / "table4_scaled_and_k5.tsv",
        ["alphabet", "k", "scaled", "min_shared_kmers", "option", *GROUP_COLUMNS],
        table4,
    )
    table5 = list(correction(args.root))
    write(
        args.out / "table5_whole_number_correction.tsv",
        ["alphabet", "k", *GROUP_COLUMNS, "pairs_corrected", "found_over_expected_corrected"],
        table5,
    )
    print(f"table 4: {len(table4)} rows; table 5: {len(table5)} rows")


if __name__ == "__main__":
    main()
