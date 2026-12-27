"""Join the found-over-expected tables of the combined settings into one table.

usage: combined_table.py COMBINED_DIR > combined_ecoli.tsv

COMBINED_DIR holds one folder per setting, ALPHABET.RULE.K.MASK, the OUT folders of
run_checks.sbatch: K is fitted or closed-form, MASK is plain or masked (`--seg-mask`). Every
setting counts places by region length (`--ka-area score-length`).
"""

import csv
import sys
from pathlib import Path

from alphabet_order import rank
from lambda_rules_table import HEADER, folder_rows


def main(combined_dir):
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow((*HEADER[:4], "mask", *HEADER[4:]))
    folders = Path(combined_dir).iterdir()
    for folder in sorted(folders, key=lambda f: (rank(f.name.split(".")[0]), f.name)):
        alphabet, rule, k_from, mask = folder.name.split(".")
        lines = (folder / "settings.txt").read_text().splitlines()
        ksize = dict(line.split("=", 1) for line in lines)["KSIZE"]
        for row in folder_rows(folder):
            out.writerow((alphabet, ksize, rule, k_from, mask, *row))


if __name__ == "__main__":
    main(*sys.argv[1:])
