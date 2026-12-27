"""python -m pytest test_collect.py"""
from collect import verdict


def rows(shuffled10, default10, shuffled_low1):
    out = []
    for search in (("real yeast", "E. coli"), ("real E. coli", "yeast")):
        for i in range(15):
            for fit, at10 in (("shuffled", shuffled10[i]), ("default", default10[i])):
                for cutoff, low in ((10, at10), (1, shuffled_low1[i] if fit == "shuffled" else 1)):
                    out.append(dict(alphabet=f"a{i}", fit=fit, queries=search[0], database=search[1],
                                    pairs_counted="unannotated", cutoff=str(cutoff),
                                    query_length_group="pooled", found_over_expected=at10, low95=low))
    return out


NAMES = [f"a{i}" for i in range(15)]


def test_holds_only_when_all_three_are_met():
    good, bad = [1] * 8 + [0.5] * 7, [0.5] * 15
    assert verdict(rows(good, bad, [1] * 15), NAMES)[1]
    assert not verdict(rows([1] * 7 + [0.5] * 8, bad, [1] * 15), NAMES)[1]
    assert not verdict(rows(good, good, [1] * 15), NAMES)[1]
    assert not verdict(rows(good, bad, [1.3] * 4 + [1] * 11), NAMES)[1]
    assert verdict(rows(good, bad, [1.3] * 3 + [1] * 12), NAMES)[1]
