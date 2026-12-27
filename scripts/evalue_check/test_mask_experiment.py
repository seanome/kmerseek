"""Known answers for the scripts of the mask experiment."""

import sys
from pathlib import Path

import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))

import mask_tables as mt  # noqa: E402
import membrane_and_related as mr  # noqa: E402

# DSPP's low-complexity stretch, as in the tests of src/rust/seg.rs.
DSPP = "ITDSDSQRESDSSDSNSSDSDSSESNSSDDSSDSDSDSDSSSDSDSSSDSSDSSSDSTIQ"

READINGS = (
    Path(__file__).resolve().parents[2]
    / "docs/evalue_check/mask_before_rule_readings.tsv"
)


def test_entropy_by_hand():
    # 8 S and 4 D: the value that src/rust/seg.rs checks.
    assert mr.entropy("SDSSDSSSDSSD") == pytest.approx(0.9182958340544896)


def test_seg_mask_hides_dspp_and_not_varied_sequence():
    varied = "ACDEFGHIKLMNPQRSTVWY"
    assert not any(mr.seg_mask(varied))
    assert all(mr.seg_mask(DSPP)[9:57])
    assert not any(mr.seg_mask("QQQQQ"))  # shorter than one window


def test_transmembrane_positions():
    # E. coli A5A616 (31 residues): TRANSMEM 5..25.
    features = 'TRANSMEM 5..25; /note="Helical"; /evidence="ECO:0000255"'
    inside = mr.transmembrane(features, 31)
    assert [i + 1 for i, x in enumerate(inside) if x] == list(range(5, 26))
    with pytest.raises(ValueError):
        mr.transmembrane(features, 20)


def test_masked_shares_count_inside_and_outside():
    proteins = [("sp|P1|X", DSPP), ("sp|P2|Y", "ACDEFGHIKLMNPQRSTVWY")]
    features = {"P1": ("TRANSMEM 20..29;",), "P2": ("TRANSMEM 1..10;",)}
    shares = mr.masked_shares(proteins, features)
    hidden = sum(mr.seg_mask(DSPP))
    assert shares == {True: (20, 10), False: (60, hidden - 10)}


def test_related_pairs_by_family_and_subfamily():
    labels = {"Q": ("PTHR1;PTHR1:SF2;",), "T": ("PTHR1:SF3;PTHR1;",)}
    family = [mr.panther_ids(labels, [n], False) for n in "QT"]
    subfamily = [mr.panther_ids(labels, [n], True) for n in "QT"]
    assert mr.related_pairs(*family) == {("Q", "T")}
    assert mr.related_pairs(*subfamily) == set()


def test_chance_of_count_by_hand():
    # Pr(2 or more) at mean 1 is 1 - 2/e.
    assert mt.chance_of_count(2, 1.0) == pytest.approx(0.2642411176571153)
    assert mt.chance_of_count(0, 3.0) == 1.0


def write_reading(root, option, pairs):
    folder = root / "hp" / option
    folder.mkdir(parents=True)
    (folder / "ecoli.sub8.random.on.ecoli.random_db.tsv").write_text(
        "class\tcutoff\tgroup\tqueries\tpairs\texpected\tfound_over_expected\n"
        f"all\t10.0\tpooled\t100\t{pairs}\t1000\t{pairs / 1000}\n"
    )


def test_verdict_and_control(tmp_path):
    for option, pairs in zip("ABCD", (800, 1000, 1300, 790)):
        write_reading(tmp_path, option, pairs)
    table = mt.read(tmp_path)
    lines = list(mt.verdict(table, ["ecoli"]))
    assert [line.split(" | ")[-1] for line in lines[2:6]] == [
        "yes |",
        "yes |",
        "no |",
        "yes |",
    ]
    # C is 30% from B, so the control fails; D is 1.25% from A.
    assert "NO" in list(mt.control(table))[2]
    row = list(mt.options(table))[2]
    assert row.endswith("| 0.80 | 1.00 | 1.30 | 0.79 | yes, no, no |")


def test_chance_of_large_and_rare_counts():
    # 7,590 pairs expected: exp(-7590) is zero in floating point.
    assert mt.chance_of_count(7590, 7590.0) == pytest.approx(0.5, abs=0.01)
    # Pr(10 or more) at mean 0.01 is 0.01^10 / 10! to three digits; 1 - sum gives 0.
    assert mt.chance_of_count(10, 0.01) == pytest.approx(1e-20 / 3628800, rel=1e-2)


def test_readings_come_back(tmp_path):
    for option, pairs in zip("ABCD", (800, 1000, 1300, 790)):
        write_reading(tmp_path, option, pairs)
    table = mt.read(tmp_path)
    path = tmp_path / "readings.tsv"
    path.write_text("\n".join(mt.readings(table, {"hp": "A"})) + "\n")
    assert mt.read(path) == table
    assert [line[-3:] for line in path.read_text().splitlines()[1:3]] == ["yes", "\tno"]


def test_chance_above_limit_by_hand():
    # 2 pairs expected: above 1.25 means 3 or more, 1 - 5/e^2.
    assert mt.chance_above_limit(2.0) == pytest.approx(1 - 5 / 2.718281828459045**2)


def test_gap_between_plain_and_masked():
    assert mt.gap(0.8, 0.84) == pytest.approx(0.05)
    assert mt.gap(0.0, 0.0) == 0.0
    assert mt.gap(0.0, 0.01) == float("inf")


def test_expected_by_residues_counts_long_targets_more():
    # One membrane query; one membrane target of 300 of the 400 residues in two proteins.
    queries, targets = [("Q", "A" * 100)], [("T1", "A" * 300), ("T2", "A" * 100)]
    labels = {"Q": (set(), True)}, {"T1": (set(), True), "T2": (set(), False)}
    expected = mr.weighted_expected(queries, targets, *labels)
    assert expected["pooled"] == [0.5, 0.75]
    assert expected["under 150"] == [0.5, 0.75]
    assert expected["500 and more"] == [0.0, 0.0]


def test_gbmr4_comes_before_hp_and_tied_highest_readings_are_all_named():
    lines = list(mt.options(mt.read(READINGS)))
    settings = [line.split(" | ")[0].strip("| ") for line in lines[2:332]]
    assert settings == ["gbmr4"] * 165 + ["hp"] * 165
    tied = "ecoli, real yeast, membrane pairs, E ≤ 0.1, 300 to 499"
    assert lines[334] == (
        "region-scaled with mask: 255 of 330 rows moved closer to 1; the highest reading after is 3.95 "
        f"(gbmr4, {tied}; hp, {tied})."
    )
