"""Summarize the full panel and the ten random draws held out from rule design."""

from pathlib import Path
from collections import Counter
from statistics import median
import csv
from evaluate import RULES, bins, decide


def read(name):
    with Path("tables/" + name + ".csv").open() as f:
        return list(csv.DictReader(f))


def signals(rows, field):
    counts = Counter(int(row[field]) for row in rows if row[field])
    return (
        sum(counts.values()),
        sum(v for i, v in counts.items() if i < -1),
        counts[-1],
        counts[0],
        counts[1],
        counts[2],
        counts[3],
    )


def rates(rows, title):
    fitted = [r for r in rows if r["usable"]]
    tested = [r for r in fitted if int(r["usable"]) > 8]
    print(f"\n### {title}\n")
    print(
        f"Of {len(rows)} attempts, {len(fitted)} produced a fit and {len(tested)} could test for a stop.\n"
    )
    print("| Rule | Early stops | Lost ≥4 bins | Lost ≥8 bins |")
    print("|---|---:|---:|---:|")
    for m in RULES:
        losses = [int(row[m + "_lost"]) for row in tested]
        print("|", m, "|", *(f"{sum(x>=n for x in losses)} |" for n in (1, 4, 8)))
    print(
        "\n| Added counts | Rule | Tests | ≥2 bins early | 1 early | Exact | 1 late | 2 late | Missed |"
    )
    print("|---|---|---:|---:|---:|---:|---:|---:|---:|")
    for factor in ("1.5", "2"):
        for m in RULES:
            print(
                "|",
                factor + "×",
                "|",
                m,
                "|",
                *(f"{v} |" for v in signals(tested, m + "_spike" + factor)),
            )


def wide_rises():
    """Raise the last eight or ten bins, where a correct stop can trigger the safeguard."""
    points = [bins(r) for r in read("stop_counts") if int(r["draw"]) and r["r"]]
    print("\n### Rises that cover eight or ten bins\n")
    print(
        "All random databases. A correct stop here drops at least eight bins, so the safeguard can act on it. Each test needs eight usable bins before the rise and no gaps within it. Late means the fit kept some raised bins. Missed means it kept all of them.\n"
    )
    print("| Raised bins | Added | Rule | Tests | Early | Exact | Late | Missed |")
    print("|---:|---:|---|---:|---:|---:|---:|---:|")
    for n in (8, 10):
        tests = [p for p in points if len(p) >= n + 8 and p[-1][0] - p[-n][0] == n - 1]
        for percent in (10, 20, 50, 100):
            for m in ("current", "targeted"):
                kept = [
                    decide(
                        p[:-n]
                        + [(i, round((1 + percent / 100) * c), r) for i, c, r in p[-n:]],
                        m,
                    )
                    - (len(p) - n)
                    for p in tests
                ]
                counts = (
                    sum(k < 0 for k in kept),
                    kept.count(0),
                    sum(0 < k < n for k in kept),
                    kept.count(n),
                )
                print(
                    f"| {n} | {percent}% | {m} | {len(tests)} |",
                    *(f"{v} |" for v in counts),
                )


def compare(rows, title):
    print(f"\n### {title}\n")
    print(
        "| Cutoff | Rule | Tests | Closer to 1 | Farther from 1 | Within 0.8–1.25 | Above 1.25 | Median absolute distance from 1 |"
    )
    print("|---:|---|---:|---:|---:|---:|---:|---:|")
    for c in ("100", "10", "1", "0.1"):
        subset = [r for r in rows if r["cutoff"] == c]
        if not subset:
            continue
        for m in ("current", "pooled", "later", "targeted"):
            vals = [int(r[m]) / float(r["expected"]) for r in subset]
            delta = [
                abs(int(r[m]) - float(r["expected"]))
                - abs(int(r["current"]) - float(r["expected"]))
                for r in subset
            ]
            print(
                f"| {c} | {m} | {len(vals)} | {sum(d<0 for d in delta)} | {sum(d>0 for d in delta)} | {sum(.8<=v<=1.25 for v in vals)} | {sum(v>1.25 for v in vals)} | {median(abs(v-1) for v in vals):.3f} |"
            )


if __name__ == "__main__":
    print("# Stopping tests and search results")
    print("\n[Study design and rules](../stopping.md)\n")
    print(
        "The added counts simulate a rise in the last three usable bins. Exact means the rule excluded all three and no others. Missed means the fit kept all three. The search tables compare distinct pairs found with the expected number. Closer and farther compare the absolute distance from 1 with the current rule. Ties count in neither column. Each row counts searches for the indicated subset, including unchanged results when another method changed the fit."
    )
    rows = read("stop_results")
    rates([r for r in rows if int(r["draw"]) > 0], "All random databases")
    rates([r for r in rows if int(r["draw"]) > 20], "Fresh random databases 21 to 30")
    wide_rises()
    changed = {
        (r["draw"], r["alphabet"])
        for r in rows
        if r["current_lost"] != r["targeted_lost"]
    }
    compare(
        [
            r
            for r in read("stop_pairs")
            if (r["draw"], r["alphabet"]) in changed and int(r["draw"])
        ],
        "All random searches changed by the eight-bin safeguard",
    )
    rows = [r for r in rows if int(r["draw"]) <= 20]
    rates([r for r in rows if 0 < int(r["draw"])], "First 20 random databases")
    rates([r for r in rows if int(r["draw"]) >= 11], "Random databases 11 to 20")
    pairs = read("stop_pairs")
    compare(
        [r for r in pairs if int(r["draw"]) > 20],
        "Fresh searches changed by the eight-bin safeguard",
    )
    pairs = [r for r in pairs if int(r["draw"]) <= 20]
    assert len(pairs) == 144
    changes = {
        (r["draw"], r["alphabet"]) for r in rows if r["current_lost"] != r["later_lost"]
    }
    random = [
        r for r in pairs if int(r["draw"]) and (r["draw"], r["alphabet"]) in changes
    ]
    severe = {
        (r["draw"], r["alphabet"]) for r in rows if int(r["current_lost"] or 0) >= 8
    }
    compare(random, "First 20 databases where the later rule changed the fit")
    compare(
        [r for r in random if (r["draw"], r["alphabet"]) in severe],
        "First 20 databases with at least eight bins discarded",
    )
    compare(
        [r for r in random if (r["draw"], r["alphabet"]) not in severe],
        "First 20 databases with fewer than eight bins discarded",
    )
    compare(
        [r for r in random if int(r["draw"]) >= 11],
        "Changed fits on random databases 11 to 20",
    )
    compare(
        [r for r in pairs if r["draw"] == "0"],
        "Shuffled yeast searches where either alternative changed the fit",
    )
