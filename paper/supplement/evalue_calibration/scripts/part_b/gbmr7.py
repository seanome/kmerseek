"""Summarize the gbmr7 comparison from the job output and both FASTA directories."""

import csv
import hashlib
import sys
from math import log, exp, sqrt
from statistics import linear_regression
from collections import Counter
from pathlib import Path

from make_queries import read

sources = ("194", "195")
classes = ("DN", "AEFIKLMQRVWY", "CH", "T", "S", "G", "P")
# The seven bar widths in the supplied Fig. 1 SVG, at y = 208.35.
widths = (13.23, 87.43, 5.09, 7.46, 9.26, 9.82, 6.60)


def check_fit(path):
    """Reconstruct counts per half-nat bin and the first rejection in evalue.rs."""
    rows = list(csv.DictReader(path.open()))
    bins = []
    for a, b in zip(rows, rows[1:]):
        x = float(a["x"])
        if x == 0:
            continue
        if (
            not a["reference_n_regions_at_least"]
            or not b["reference_n_regions_at_least"]
        ):
            break
        assert float(b["x"]) - x == 0.5
        n, ref = (
            int(a[key]) - int(b[key])
            for key in ("n_regions_at_least", "reference_n_regions_at_least")
        )
        bins.append((x, n, ref))
    peak = max(range(len(bins)), key=lambda i: (bins[i][1], i))
    usable = [(x, n, ref) for x, n, ref in bins[peak + 1 :] if min(n, ref) >= 30]
    base = usable[:8]
    slope, intercept = linear_regression(
        [x for x, n, r in base], [log(n / r) for x, n, r in base]
    )
    accepted = base.copy()
    for x, n, r in usable[8:]:
        predicted = intercept + slope * x
        limit = 2 * sqrt(1 / n + 1 / r) + 0.05
        if log(n / r) > predicted + limit:
            print(
                path.name,
                "stopped at",
                x,
                n,
                r,
                "ratio",
                n / r,
                "expected",
                exp(predicted),
                "limit",
                exp(predicted + limit),
            )
            break
        accepted.append((x, n, r))
    window = accepted[-8:]
    assert [x for x, n, r in window] == [
        float(a["x"]) for a in rows if a["in_fit"] == "true"
    ]
    slope, _ = linear_regression(
        [x for x, n, r in window], [log(n) for x, n, r in window]
    )
    assert abs(slope + float(rows[0]["r_database"])) < 1e-9
    print(path.name, "slope magnitude", -slope)
    # Compare the same high scores in both databases, independent of the stopping test.
    late = [(x, log(n)) for x, n, r in bins if 18.5 <= x < 22.5]
    assert len(late) == 8
    tail_slope, _ = linear_regression(*zip(*late))
    at20 = next(a for a in rows if float(a["x"]) == 20)
    print(
        "common interval slope magnitude",
        -tail_slope,
        "at 20",
        at20["n_regions_at_least"],
        at20["fitted_n_regions_at_least"],
    )


def composition(path):
    records = read(path)
    residues = Counter("".join(seq for _, seq in records))
    counts = [sum(residues[aa] for aa in group) for group in classes]
    return [c / sum(counts) for c in counts]


def report(label, shares):
    p = sum(v**2 for v in shares)
    print(label, "largest class, same class, share of matches, identical 10-mer")
    print(shares[1], p, shares[1] ** 2 / p, p**10)


report("Fig. 1", [w / sum(widths) for w in widths])
if len(sys.argv) == 1:
    for source in sources:
        check_fit(Path(f"tables/gbmr7_{source}.csv"))
    sys.exit(0)

out = Path(sys.argv[1])
for source in sources:
    check_fit(out / f"{source}.csv")
    db = out.parent / source / "ecoli_random.fasta"
    report(source, composition(db))
    for path in db.parent.glob("ecoli_random*.fasta"):
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        assert any(
            line.startswith(digest) and line.endswith(f"/{source}/{path.name}")
            for line in (out / "inputs.sha256").read_text().splitlines()
        )

with open("tables/gbmr7_swap.csv", "w") as file:
    writer = csv.writer(file, lineterminator="\n")
    writer.writerow(
        ["query", "database", "fit", "cutoff", "queries", "found", "expected", "ratio"]
    )
    for q in sources:
        for db in sources:
            for fit in sources:
                stem = f"q{q}.db{db}.fit{fit}"
                log = (out / f"{stem}.log").read_text()
                assert (
                    "--ka-k and --ka-r-database" in log and "Total queries: 551" in log
                )
                rows = list(csv.reader((out / f"{stem}.counts").open()))
                assert len(rows) == 20
                for c, g, n, f, e, v in rows:
                    if g != "all":
                        continue
                    assert int(n) == 551 and float(e) == float(c) * 551
                    assert sum(
                        int(r[3]) for r in rows if r[0] == c and r[1] != "all"
                    ) == int(f)
                    assert abs(int(f) / float(e) - float(v)) < 1e-10
                    writer.writerow([q, db, fit, c, n, f, e, v])
