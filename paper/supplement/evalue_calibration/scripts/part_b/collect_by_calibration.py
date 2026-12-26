#!/usr/bin/env python3
"""Join the found-over-expected rows of every calibration into part_b_by_calibration.csv.

    python collect_by_calibration.py --results FOLDER --tables ../../tables

FOLDER holds out_base (the default) and all_<calibration>, each with one folder per alphabet.
Searches with no numbers go to part_b_by_calibration_not_run.csv with the reason.
"""

import argparse
import csv
from pathlib import Path

from collect import fit_lines, reason, write

FOLDERS = {"default": "out_base", **{c: f"all_{c}" for c in (
    "shuffled", "pair", "scaled", "mink1", "auto", "area", "filter")}}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--tables", type=Path, required=True)
    args = parser.parse_args()
    with open(args.tables / "alphabets.csv", newline="") as f:
        names = [r["alphabet"] for r in csv.DictReader(f)]
    rows, missing = [], []
    for calibration, folder_name in FOLDERS.items():
        for name in names:
            if name in ("gbmr4", "protein20"):
                continue
            folder = args.results / folder_name / name
            if not folder.exists():
                missing.append(dict(calibration=calibration, alphabet=name, reason="not run"))
                continue
            log = folder / "base.index.log"
            why = reason(folder, "base", fit_lines(log.read_text()) if log.exists() else "")
            if why:
                missing.append(dict(calibration=calibration, alphabet=name, reason=why[1]))
                continue
            with open(folder / "base.rows.csv", newline="") as f:
                rows += [{"calibration": calibration} | r for r in csv.DictReader(f)]
    write(args.tables / "part_b_by_calibration.csv", list(rows[0]), rows)
    write(args.tables / "part_b_by_calibration_not_run.csv",
          ("calibration", "alphabet", "reason"), missing)
    print(len(rows), "rows;", len(missing), "not measured")


if __name__ == "__main__":
    main()
