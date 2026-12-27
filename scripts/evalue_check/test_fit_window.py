"""Tests of fit_window.py on counts with a known answer."""

import math

import fit_window as fw
import pytest


def straight(slope, low=10, high=40, top=100_000):
    """Counts falling by exp(-slope / 2) per bin from `top` at bin `low`."""
    return {b: round(top * math.exp(-slope * (b - low) / 2)) for b in range(low, high)}


def test_fit_reads_the_highest_eight_bins_with_30_regions():
    counts = straight(0.8)
    # 100000 e^(-0.4 n) is 33.5 at n = 20 and 22.5 at n = 21, so bin 30 is the last one.
    slope, _, low, high = fw.fit(counts, counts)
    assert (low, high) == (23, 30)
    assert slope == pytest.approx(0.8, abs=0.01)


def test_fit_stops_below_a_jump_over_the_shuffled_counts():
    shuffled = straight(0.8)
    counts = {b: n * 3 if b >= 25 else n for b, n in shuffled.items()}
    assert fw.fit(counts, shuffled)[2:] == (17, 24)


def test_fit_needs_four_bins():
    counts = {10: 1000, 11: 500, 12: 200, 13: 100}
    assert fw.fit(counts, counts) is None


def test_times_apart_by_hand():
    # Same K, slopes 0.7 and 0.8, ln(K m n) = 14: E = 1 at x = 20 and 17.5, mean 18.75;
    # E = 0.001 at ln(1000) / 0.75 = 9.2103 more, 27.9603.
    params = [(0.0, 0.7, math.exp(14)), (0.0, 0.8, math.exp(14))]
    assert fw.times_apart(params, 1) == pytest.approx(math.exp(0.1 * 18.75))
    assert fw.times_apart(params, 1e-3) == pytest.approx(
        math.exp(0.1 * 27.9603), rel=1e-5
    )


def test_split_keeps_every_region():
    counts = {10: 1000, 11: 500, 12: 0}
    a, b = fw.split(counts, fw.np.random.default_rng(1))
    assert {k: a[k] + b[k] for k in counts} == counts
    assert 400 < a[10] < 600


def test_index_rows_turns_at_least_counts_into_bins():
    fixed = {"query_residues": "6", "database_residues": "10", "n_queries": "2"}
    fixed |= {"k": "0.1", "r_database": "0.8"}
    cells = [("0.0", "9", ""), ("0.5", "7", "4"), ("1.0", "2", "4"), ("1.5", "2", "")]
    names = ("x", "n_regions_at_least", "reference_n_regions_at_least")
    rows = [dict(zip(names, c)) | fixed for c in cells]
    got = [r[3:6] for r in fw.index_rows("HP", "yeast", 1, rows)]
    assert got == [("0", 2, 0), ("0.5", 5, 0), ("1", 0, 4), ("1.5", 2, 0)]


def test_a_ratio_that_levels_off_is_not_taken_for_relatives_above_one_kmer():
    # Real over shuffled falls to 1 at bin 21 and stays there, as polarity4 does on E. coli.
    shuffled = straight(0.8)
    counts = {b: round(n * math.exp(0.1 * max(0, 21 - b))) for b, n in shuffled.items()}
    # Below one k-mer the falling ratio is carried on, so the level part looks like an excess.
    assert fw.fit(counts, shuffled)[3] < 30
    slope, _, low, high = fw.fit(counts, shuffled, lowest=21)
    assert (low, high) == (23, 30)
    assert slope == pytest.approx(0.8, abs=0.01)
