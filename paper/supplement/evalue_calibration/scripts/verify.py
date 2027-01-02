"""Validate the source tables, group totals and outputs without the plot selectors."""

from pathlib import Path
import csv, math, struct
from collections import defaultdict


def read(path):
    with Path("tables", path).open() as source:
        return list(
            csv.DictReader(source, delimiter="\t" if path.endswith(".tsv") else ",")
        )


def verify_search(rows, precision):
    grouped = defaultdict(dict)
    for r in rows:
        key = r["stem"], float(r["cutoff"])
        length = r["query_length_group"]
        assert length not in grouped[key]
        q = int(r["n_queries"])
        f = int(r["pairs_found"])
        e = float(r["pairs_expected"])
        assert math.isclose(q * key[1], e, abs_tol=1e-7), r
        assert abs(f / e - float(r["found_over_expected"])) <= precision, r
        grouped[key][length] = q, f
    for key, groups in grouped.items():
        pooled = groups.pop("all")
        assert tuple(map(sum, zip(*groups.values()))) == pooled, (key, groups, pooled)
    return grouped


if __name__ == "__main__":
    table = read("found_over_expected_all_runs.csv")
    assert len(table) == 1304 and len({r["stem"] for r in table}) == 67
    verify_search(table, 0.00005001)
    b = read("part_b_found_over_expected.csv")
    groups = verify_search(b, 1e-9)
    assert len(groups) * 5 == len(b)
    assert len({r["alphabet"] for r in read("alphabets.csv")}) == 24
    failed = read("part_b_not_run.csv")
    assert all(r["reason"] != "not measured (not started)" for r in failed)
    expected = {
        (mode, a, q)
        for a in (r["alphabet"] for r in read("alphabets.csv"))
        for mode in (
            ["auto", "area", "filter"]
            if a in ["hp_lehninger2", "protein20", "gbmr4"]
            else ["default"]
        )
        for q in ["base", "known"]
    }
    expected.update(("check", "hp_lehninger2", q) for q in ("base", "known"))
    absent = {(r["mode"], r["alphabet"], r["run"]) for r in failed}
    completed = {tuple(r["stem"].split(".")) for r in b}
    assert not absent & completed and absent | completed == expected
    assert len(b) == 20 * len(completed)
    for q in ("base", "known"):

        def counts(mode):
            return {
                (r["cutoff"], r["query_length_group"]): r["pairs_found"]
                for r in b
                if r["stem"] == mode + ".hp_lehninger2." + q
            }

        assert len(counts("check")) == 20 and counts("check") == counts("auto")
    automatic = [
        r
        for r in read("part_b_fitted_constants.csv")
        if r["index_name"] == "auto" and r["alphabet"] == "protein20"
    ]
    assert {r["database"] for r in automatic} == {
        "E. coli",
        "random, E. coli composition",
    }
    for r in automatic:
        assert float(r["K"]) == float(r["closed_form_K_computed"]) > 0
        assert float(r["r_database"]) == 1
        assert not any(
            r[c] for c in ("fit_x_low_nats", "fit_x_high_nats", "rms_of_fit")
        )
    for run, n in [("base", 759), ("known", 551)]:
        rows = [
            r
            for r in b
            if r["stem"] == f"auto.protein20.{run}" and r["query_length_group"] == "all"
        ]
        assert {float(r["cutoff"]) for r in rows} == {100, 10, 1, 0.1}
        assert all(int(r["n_queries"]) == n for r in rows)
    print(len(table), len(b), "rows checked")
    for r in read("p3b/membrane_pairs_real_and_reversed.tsv"):
        assert int(r["pairs_found"]) == int(r["both_membrane_found"]) + int(
            r["other_found"]
        )
        assert (
            abs(
                float(r["pairs_expected"])
                - float(r["both_membrane_expected"])
                - float(r["other_expected"])
            )
            < 0.0002
        )
    for file in Path("figures").glob("S*.png"):
        w, h = struct.unpack(">II", file.read_bytes()[16:24])
        assert w <= 2100 and h <= 2700
        assert file.with_suffix(".pdf").read_bytes().startswith(b"%PDF")
    assert len(list(Path("figures").glob("S*.png"))) == 7
