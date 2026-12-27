"""Tests of ka_queries_tables.py. The readings are made up so each answer can be done by hand."""

import pytest
from ka_queries_tables import checks, collect


def reading(few, many):
    return {
        **{(200, i): v for i, v in enumerate(few, 1)},
        **{(1000, i): v for i, v in enumerate(many, 1)},
    }


def test_closer_together_and_closer_to_1():
    c = checks({"a": reading([0.2, 0.6, 1.0], [0.8, 0.9, 1.0])})
    assert c[200]["median_spread"] == pytest.approx(0.8)
    assert c[1000]["median_spread"] == pytest.approx(0.2)
    assert c[200]["distance"] == pytest.approx(0.4)  # (0.8 + 0.4 + 0) / 3
    assert c[1000]["distance"] == pytest.approx(0.1)
    assert c["closer_together"] and c["not_further_from_1"] and c["newly_above"] == []


def test_steady_but_further_from_1_fails():
    c = checks({"a": reading([0.5, 0.7, 0.9], [0.0, 0.0, 0.0])})
    assert c["closer_together"]
    assert not c["not_further_from_1"]


def test_newly_above_the_limit():
    c = checks({"a": reading([1.2, 1.2], [1.3, 1.4]), "b": reading([1.3, 1.3], [1.4, 1.4])})
    assert c["newly_above"] == ["a"]


def test_missing_draw_is_refused():
    with pytest.raises(ValueError, match="draws"):
        checks({"a": reading([0.5, 0.6, 0.7], [0.5, 0.6])})


def test_run_without_a_fit_is_refused(tmp_path):
    folder = tmp_path / "gbmr4.k10.q200.s1"
    folder.mkdir()
    (folder / "ecoli.no_fit").touch()
    with pytest.raises(ValueError, match="no fit"):
        collect(tmp_path, ["ecoli"])
