"""Rank the settings of each alphabet at each k-mer size, and join the score tables.

usage: choose_per_ksize.py SCORES_OUT CHOSEN_OUT KSIZE=at_each_score.tsv [KSIZE=... ...]

The rule is that of choose_settings.py, applied to one k-mer size at a time. Both outputs are the
usual tables with a first column `ksize`. CHOSEN_OUT is in the order of alphabet_order.py, then by
k-mer size.
"""

import csv
import sys

from alphabet_order import rank as place
from choose_settings import COLUMNS, passes, ranked


def main(scores_out, chosen_out, *tables):
    seen, chosen_rows = set(), []
    with open(scores_out, "w") as scores_file, open(chosen_out, "w") as chosen_file:
        scores = csv.writer(scores_file, delimiter="\t", lineterminator="\n")
        chosen = csv.writer(chosen_file, delimiter="\t", lineterminator="\n")
        chosen.writerow(("ksize", *COLUMNS))
        for number, item in enumerate(tables):
            ksize, path = item.split("=", 1)
            with open(path) as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            if number == 0:
                scores.writerow(("ksize", *rows[0]))
            scores.writerows((ksize, *row.values()) for row in rows)
            for alphabet, settings in ranked(rows).items():
                assert (alphabet, ksize) not in seen, (alphabet, ksize)
                seen.add((alphabet, ksize))
                for rank, (setting, summary) in enumerate(settings, 1):
                    above, distance, low, high, group, sure = summary
                    numbers = (f"{v:.3f}" for v in (distance, low, high, group))
                    verdict = "yes" if passes(above) else "no"
                    name = setting.split(".")[1:]
                    chosen_rows.append((ksize, alphabet, rank, *name, verdict, *numbers, above, sure))
        chosen.writerows(sorted(chosen_rows, key=lambda r: (place(r[1]), int(r[0]), r[2])))


if __name__ == "__main__":
    main(*sys.argv[1:])
