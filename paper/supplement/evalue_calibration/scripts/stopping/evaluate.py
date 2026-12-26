"""Replay the default stop and test alternatives on the same histograms."""

import csv
from math import log, exp, sqrt, isclose
from statistics import linear_regression
from pathlib import Path

RULES = ("current", "direct", "confirmed", "pooled", "later", "targeted")


def unpack(s):
    return {int(x): int(n) for x, n in (p.split(":") for p in s.split())}


def bins(row):
    actual, ref = map(unpack, (row["counts"], row["reference"]))
    count = {i: v - actual.get(i + 1, 0) for i, v in actual.items()}
    peak = max((i for i in count if i), key=lambda i: (count[i], i))
    return [
        (i, c, ref[i] - ref.get(i + 1, 0))
        for i, c in count.items()
        if i > peak and c >= 30 and i in ref and ref[i] - ref.get(i + 1, 0) >= 30
    ]


def decide(points, rule):
    """Return number of bins retained. The first eight establish the current trend."""
    if rule == "targeted":
        end = decide(points, "current")
        return decide(points, "later") if len(points) - end >= 8 else end
    if rule == "later":
        return max(decide(points, "current"), decide(points, "pooled"))
    if len(points) <= 8:
        return len(points)
    if rule == "pooled":
        for j in range(8, len(points) - 1):
            i, c, r = points[j]
            k, d, t = points[j + 1]
            if k != i + 1 or c <= r or d <= t:
                continue
            if log((c + d) / (r + t)) > 2.5 * sqrt(1 / (c + d) + 1 / (r + t)) + 0.05:
                return j
        return len(points)
    slope, offset = linear_regression(
        [i for i, c, r in points[:8]], [log(c / r) for i, c, r in points[:8]]
    )
    prev = None
    for j, (i, c, r) in enumerate(points[8:], 8):
        baseline = slope * i + offset if rule == "current" else 0
        excess = log(c / r) - baseline > 2 * sqrt(1 / c + 1 / r) + 0.05
        if excess:
            if rule != "confirmed":
                return j
            if prev == i - 1:
                return j - 1
            prev = i
        else:
            prev = None
    return len(points)


def fit(window, row):
    slope, b = linear_regression(
        [i for i, c, r in window[-8:]], [log(c) for i, c, r in window[-8:]]
    )
    if slope >= 0:
        return None, None
    size = int(row["query_residues"]) * int(row["database_residues"])
    return -2 * slope, exp(b) / size / (1 - exp(slope))


def evaluate(row):
    if not row["r"]:
        return {}
    pts = bins(row)
    n = len(pts)
    res = dict(usable=n)
    for rule in RULES:
        end = decide(pts, rule)
        r, k = fit(pts[:end], row)
        if rule == "current":
            if end < n:
                i, c, ref = pts[end]
                slope, base = linear_regression(
                    [j for j, u, v in pts[:8]], [log(u / v) for j, u, v in pts[:8]]
                )
                res.update(
                    trend_per_bin=slope,
                    extrapolated_ratio=exp(base + slope * i),
                    observed_ratio=c / ref,
                    direct_limit=exp(0.05 + 2 * sqrt(1 / c + 1 / ref)),
                )
            # in_fit records the whole interval, including sparse bins skipped by Rust.
            selected = pts[:end][-8:]
            assert list(range(selected[0][0], selected[-1][0] + 1)) == list(
                map(int, row["selected"].split())
            ), row["alphabet"]
            assert (float(row["stop"]) if row["stop"] else None) == (
                pts[end][0] / 2 if end < n else None
            )
            assert isclose(float(row["r"]), r) and isclose(float(row["k"]), k)
        res[rule + "_lost"] = n - end
        res[rule + "_r"] = r
        res[rule + "_k"] = k
        if n >= 11 and pts[-1][0] - pts[-3][0] == 2:
            for factor in (1.5, 2):
                spiked = pts[:-3] + [(i, round(factor * c), m) for i, c, m in pts[-3:]]
                res[rule + "_spike" + str(factor)] = decide(spiked, rule) - (n - 3)
    return res


if __name__ == "__main__":
    data = []
    for row in csv.DictReader(Path("tables/stop_counts.csv").open()):
        data.append(dict(draw=row["draw"], alphabet=row["alphabet"], **evaluate(row)))
    with open("tables/stop_results.csv", "w") as f:
        w = csv.DictWriter(
            f, list(dict.fromkeys(k for d in data for k in d)), lineterminator="\n"
        )
        w.writeheader()
        w.writerows(data)
    sizes = {
        r["alphabet"]: r["k"]
        for r in csv.DictReader(Path("tables/alphabets.csv").open())
    }
    for cohort in ("stop-search", "repeat-search", "fresh-search"):
        with open(f"tables/{cohort}.tsv", "w") as f:
            for row in data:
                d = int(row["draw"])
                if cohort != (
                    "stop-search"
                    if d <= 2
                    else "repeat-search" if d <= 20 else "fresh-search"
                ):
                    continue
                if d > 20 and row.get("current_lost") == row.get("targeted_lost"):
                    continue
                if not row.get("usable") or row["current_lost"] == row["pooled_lost"]:
                    continue
                for method in ("current", "pooled"):
                    print(
                        row["draw"],
                        row["alphabet"],
                        sizes[row["alphabet"]],
                        method,
                        row[method + "_k"],
                        row[method + "_r"],
                        sep="\t",
                        file=f,
                    )
