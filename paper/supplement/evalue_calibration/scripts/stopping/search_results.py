"""Combine paired searches. The later rule always selects one of the two search fits."""

import csv
from pathlib import Path
import sys
from math import isclose


def combined(directories):
    fits = {
        (r["draw"], r["alphabet"]): r
        for r in csv.DictReader(Path("tables/stop_results.csv").open())
    }
    hashes = {
        r["draw"]: r["database_sha256"]
        for r in csv.DictReader(Path("tables/stop_counts.csv").open())
    }
    files = {}
    for root in directories:
        for path in root.glob("*.counts"):
            assert path.stem not in files
            files[path.stem] = path
    pairs = {}
    for cohort in ("stop-search", "repeat-search", "fresh-search"):
        for line in Path(f"tables/{cohort}.tsv").read_text().splitlines():
            draw, a, k, method, K, r = line.split()
            path = files.pop(f"{draw}.{a}.{method}")
            fit = fits[draw, a]
            assert float(fit[method + "_r"]) == float(r) and float(
                fit[method + "_k"]
            ) == float(K)
            if int(draw) > 2:
                assert (path.parent / f"{draw}.hash").read_text().split()[0] == hashes[
                    draw
                ]
            log = path.with_suffix(".log").read_text()
            assert (
                f"K {float(K):.4f}, r_database {float(r):.3f} (--ka-k and --ka-r-database)"
                in log
            ), path
            n = 551 if int(draw) else 759
            assert f"Total queries: {n}" in log
            rows = list(csv.reader(path.open()))
            assert len(rows) == len({(c, g) for c, g, *_ in rows}) == 20
            for c, g, q, f, e, v in rows:
                if g != "all":
                    continue
                assert int(q) == n and isclose(float(e), float(c) * n)
                assert isclose(int(f) / float(e), float(v))
                for i in (2, 3):
                    assert sum(
                        int(rec[i]) for rec in rows if rec[0] == c and rec[1] != "all"
                    ) == int(q if i == 2 else f)
                p = pairs.setdefault(
                    (int(draw), a, -float(c)),
                    dict(draw=draw, alphabet=a, cutoff=c, queries=q, expected=e),
                )
                p[method] = int(f)
                if fit[method + "_lost"] == fit["later_lost"]:
                    p["later"] = int(f)
                if fit[method + "_lost"] == fit["targeted_lost"]:
                    p["targeted"] = int(f)
    assert not files
    for key, p in sorted(pairs.items()):
        assert {"current", "pooled", "later", "targeted"} <= p.keys()
        yield p


if __name__ == "__main__":
    rows = list(combined(list(map(Path, sys.argv[1:]))))
    with open("tables/stop_pairs.csv", "w") as file:
        w = csv.DictWriter(
            file,
            "draw alphabet cutoff queries expected current pooled later targeted".split(),
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(rows)
