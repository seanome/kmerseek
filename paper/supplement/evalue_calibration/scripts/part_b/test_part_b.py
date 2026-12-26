"""python -m pytest scripts/part_b"""
from collections import Counter

import found_over_expected as foe
import make_queries as mq


def row(query, target, evalue):
    return {"query_name": query, "target_name": target, "region_evalue": evalue}


def test_three_pairs_from_four_queries_is_0_75():
    rows = [row("a", "x", "0.5"), row("a", "x", "30"), row("a", "y", "1"),
            row("b", "x", "0.9"), row("b", "y", "1.1"), row("c", "x", "")]
    lengths = {"a": 100, "b": 149, "c": 150, "d": 500}
    got = {(c, g): (n, found, ratio)
           for c, g, n, found, _, ratio in foe.table(foe.lowest_evalues(rows), lengths)}
    assert got[1, "all"] == (4, 3, 0.75)
    assert got[1, "under 150"] == (2, 3, 1.5)
    assert got[1, "150-299"] == (1, 0, 0)
    assert got[10, "all"] == (4, 4, 0.1)
    assert (1, "300-499") not in got


def test_random_proteins_keep_lengths_and_names():
    proteome = [("p1", "AAAA"), ("p2", "CCAAGG")]
    made = mq.randomized(proteome, proteome, 1)
    assert [(h, len(s)) for h, s in made] == [("p1", 4), ("p2", 6)]
    assert set(Counter("".join(s for _, s in made))) <= set("ACG")
