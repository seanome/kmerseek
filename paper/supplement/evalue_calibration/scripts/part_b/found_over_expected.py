"""Count each pair once and include queries without hits."""

import csv, sys, math
from make_queries import read


def count(records, hits):
    group = {
        n: (
            "under 150"
            if len(s) < 150
            else "150-299" if len(s) < 300 else "300-499" if len(s) < 500 else "500+"
        )
        for n, s in records
    }
    best = {}
    for row in hits:
        pair = (row["query_name"].split()[0], row["target_name"])
        assert pair[0] in group, pair
        e = float(row["region_evalue"])
        assert math.isfinite(e) and e >= 0
        best[pair] = min(e, best.get(pair, math.inf))
    for g in ["all", "under 150", "150-299", "300-499", "500+"]:
        n = sum(g == "all" or v == g for v in group.values())
        if n:
            for c in (100, 10, 1, 0.1):
                f = sum(
                    e <= c and (g == "all" or group[q] == g)
                    for (q, t), e in best.items()
                )
                yield c, g, n, f, c * n, f / (c * n)


if __name__ == "__main__":
    if len(sys.argv) == 1:
        sample = [
            dict(query_name="a", target_name=t, region_evalue=e)
            for t, e in zip("xxyzw", [3, 1, 0.2, 0.1, 2])
        ]
        assert list(count([(n, "M") for n in "abcd"], sample))[2][-1] == 0.75
    else:
        csv.writer(sys.stdout).writerows(
            count(read(sys.argv[1]), csv.DictReader(open(sys.argv[2])))
        )
