import csv
import unittest
from pathlib import Path
from evaluate import decide, evaluate, RULES


class Stops(unittest.TestCase):
    def setUp(self):
        self.base = [(i, 1000, 1000) for i in range(8)]

    def test_isolated_peak(self):
        data = self.base + [(8, 1800, 1000), (9, 1000, 1000), (10, 1800, 1000)]
        self.assertEqual([decide(data, r) for r in RULES], [8, 8, 11, 11, 11, 8])

    def test_gap_not_confirmation(self):
        data = self.base + [(8, 1800, 1000), (10, 1800, 1000)]
        for rule in ("confirmed", "pooled", "later"):
            self.assertEqual(decide(data, rule), 10)

    def test_consecutive_excess_excludes_first_bin(self):
        data = self.base + [(8, 1000, 1000), (9, 1800, 1000), (10, 1800, 1000)]
        self.assertEqual([decide(data, r) for r in RULES], [9, 9, 9, 9, 9, 9])

    def test_short_histogram(self):
        for r in RULES:
            self.assertEqual(decide(self.base, r), 8)
        self.assertEqual(evaluate({"r": ""}), {})

    def test_first_two_draws(self):
        with Path("tables/stop_counts.csv").open() as f:
            rows = {
                int(r["draw"]): r for r in csv.DictReader(f) if r["alphabet"] == "gbmr7"
            }
        for d in (1, 2):
            with Path(f"tables/gbmr7_{193+d}.csv").open() as f:
                saved = next(csv.DictReader(f))
            self.assertEqual(float(rows[d]["r"]), float(saved["r_database"]))
            self.assertEqual(float(rows[d]["k"]), float(saved["k"]))
            result = evaluate(rows[d])
            self.assertEqual(result["current_lost"], 25 if d == 1 else 0)
            self.assertEqual(result["confirmed_lost"], 0)
            self.assertEqual(result["later_lost"], 0)

    def test_complete_panel(self):
        with Path("tables/alphabets.csv").open() as f:
            expected = {
                (str(i), r["alphabet"])
                for r in csv.DictReader(f)
                for i in (range(31) if r["alphabet"] != "cys2" else [1])
            }
        with Path("tables/stop_counts.csv").open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), len(expected))
        self.assertEqual({(r["draw"], r["alphabet"]) for r in rows}, expected)
        self.assertEqual(len({(r["draw"], r["database_sha256"]) for r in rows}), 31)
        self.assertEqual(len({r["database_sha256"] for r in rows}), 31)
        for row in rows:
            fit = evaluate(row)
            if fit:
                self.assertEqual(
                    fit["later_lost"], min(fit["current_lost"], fit["pooled_lost"])
                )

    def test_search_matches_decision(self):
        with Path("tables/stop_results.csv").open() as f:
            rows = {
                (r["draw"], r["alphabet"]): r
                for r in csv.DictReader(f)
                if r["current_lost"]
                != r["pooled_lost" if int(r["draw"]) <= 20 else "targeted_lost"]
            }
        with Path("tables/stop_pairs.csv").open() as f:
            pairs = list(csv.DictReader(f))
        self.assertEqual(len(pairs), len(rows) * 4)
        self.assertEqual(
            {(r["draw"], r["alphabet"], r["cutoff"]) for r in pairs},
            {(d, a, c) for d, a in rows for c in ("100", "10", "1", "0.1")},
        )
        for p in pairs:
            row = rows[p["draw"], p["alphabet"]]
            which = (
                "current"
                if int(row["current_lost"]) < int(row["pooled_lost"])
                else "pooled"
            )
            self.assertEqual(p["later"], p[which])
            self.assertEqual(
                p["targeted"],
                p[which] if int(row["current_lost"]) >= 8 else p["current"],
            )
            self.assertAlmostEqual(
                float(p["expected"]),
                float(p["cutoff"]) * (759 if p["draw"] == "0" else 551),
            )


if __name__ == "__main__":
    unittest.main()
