"""Select both searches only if the eight-bin safeguard changes the fit."""

import csv, sys
from pathlib import Path
from collect import collect
from evaluate import evaluate

sizes = {r["alphabet"]: r["k"] for r in csv.DictReader(open(sys.argv[2]))}
for row in collect(Path(sys.argv[1])):
    result = evaluate(row)
    if (
        not result
        or result["current_lost"] < 8
        or result["current_lost"] == result["later_lost"]
    ):
        continue
    a = row["alphabet"]
    for m in ("current", "pooled"):
        print(a, sizes[a], m, result[m + "_k"], result[m + "_r"], sep="\t")
