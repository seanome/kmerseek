"""Join the found-over-expected tables of every alphabet x lambda rule x K into one table.

usage: lambda_rules_table.py DEFAULT_RULE_DIR OTHER_RULES_DIR > lambda_rules_ecoli.tsv

DEFAULT_RULE_DIR holds ALPHABET.K folders (rule region-length-scaled), OTHER_RULES_DIR holds
ALPHABET.RULE.K folders; both are OUT folders of run_checks.sbatch. K is fitted or closed-form.
Real queries are split into pairs that share no annotation: two membrane proteins, or other.
"""

import csv
import sys
from pathlib import Path

from alphabet_order import rank

CHANCE = {
    "ecoli.sub8.random.on.ecoli.random_db": "random on random",
    "ecoli.sub8.shuffled.on.ecoli": "shuffled E. coli",
    "yeast.sub8.shuffled.on.ecoli": "shuffled yeast",
    "yeast.sub8.reversed.on.ecoli": "reversed yeast",
}
REAL = {
    "unannotated_membrane": "real yeast, membrane pairs",
    "unannotated_other": "real yeast, other pairs",
}
HEADER = ("alphabet", "ksize", "lambda_rule", "k_from", "query_kind", "cutoff", "group")
HEADER += ("queries", "pairs", "expected", "found_over_expected")


def read_rows(path):
    """The rows of a found_over_expected.py table, without its header."""
    with open(path) as handle:
        return list(csv.reader(handle, delimiter="\t"))[1:]


def runs(default_dir, other_dir):
    """(alphabet, rule, k_from, folder) of every finished run, as in alphabet_order.py."""
    found = []
    for folder in sorted(Path(default_dir).iterdir()):
        alphabet, k_from = folder.name.split(".")
        found.append((alphabet, "region-length-scaled", k_from, folder))
    for folder in sorted(Path(other_dir).iterdir()):
        found.append((*folder.name.split("."), folder))
    return sorted(found, key=lambda run: rank(run[0]))


def folder_rows(folder):
    """Yield (query kind, cutoff, group, queries, pairs, expected, ratio) of one run."""
    for stem, kind in CHANCE.items():
        for row in read_rows(folder / f"{stem}.tsv"):
            yield (kind, *row[1:])
    for row in read_rows(folder / "yeast.sub8.on.ecoli.classes.tsv"):
        if row[0] in REAL:
            yield (REAL[row[0]], *row[1:])


def main(default_dir, other_dir):
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(HEADER)
    for alphabet, rule, k_from, folder in runs(default_dir, other_dir):
        settings = dict(
            line.split("=", 1) for line in (folder / "settings.txt").read_text().splitlines()
        )
        for row in folder_rows(folder):
            out.writerow((alphabet, settings["KSIZE"], rule, k_from, *row))


if __name__ == "__main__":
    main(*sys.argv[1:])
