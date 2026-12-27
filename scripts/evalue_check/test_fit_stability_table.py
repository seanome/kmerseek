"""Known answers for the tables read from index logs. The log lines are the ones
`KaHalves` prints; `evalue::tests::warning_fires` checks the same text in Rust."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))

import fit_stability_table as fst  # noqa: E402

LINE = "  Fit on two halves of the calibration proteins: "
APART = (
    LINE
    + "half A K 1.000e-2, r_database 0.8400; half B K 1.000e-2, r_database 0.4000; "
    "E-value of A over B 1.228e-2 at x 10.00, r_database gap 0.4400; halves_disagree yes\n"
    "  WARNING: the two half-fits disagree (limits: ...)\n"
)
EQUAL = (
    LINE
    + "half A K 1.000e-2, r_database 0.8400; half B K 1.000e-2, r_database 0.8400; "
    "E-value of A over B 1.000e0 at x 10.00, r_database gap 0.0000; halves_disagree no\n"
)
FAILED = (
    LINE + "half A K 1.000e-2, r_database 0.8400; half B no fit; "
    "halves_disagree not_computed\n  WARNING: half-fit failed: ...\n"
)
NO_FIT = "  200 queries gave 64 regions, ...; nothing stored.\n"


def write_seed(folder, seed, log, fitted=True):
    base = folder / f"ecoli.seed{seed}"
    Path(f"{base}.index.log").write_text(log)
    if fitted:
        Path(f"{base}.fit.csv").write_text("x,r_database,k\n0.0,0.62,0.0131\n")


def test_fit_rows_read_the_log(tmp_path):
    for seed, log in enumerate((APART, EQUAL, FAILED), start=1):
        write_seed(tmp_path, seed, log)
    write_seed(tmp_path, 4, NO_FIT, fitted=False)
    rows = [fst.fit_row("HP", "ecoli", seed, tmp_path) for seed in fst.SEEDS]
    full = ("fitted line", "0.0131", "0.620")
    a = ("0.01", "0.840")
    assert rows == [
        ("HP", "E. coli", 1, *full, *a, "0.01", "0.400", "0.0123", "0.440", "yes"),
        ("HP", "E. coli", 2, *full, *a, *a, "1", "0.000", "no"),
        ("HP", "E. coli", 3, *full, *a, "", "", "", "", "not computed"),
        ("HP", "E. coli", 4, "no fit", *[""] * 8, "not computed"),
    ]
    assert fst.warned(rows) == [("HP", "E. coli", "fired in 1 of 4 seeds", 2)]


def test_a_verdict_without_its_warning_is_refused(tmp_path):
    write_seed(tmp_path, 1, APART.splitlines()[0])
    with pytest.raises(ValueError, match="do not match"):
        fst.fit_row("HP", "ecoli", 1, tmp_path)


@pytest.mark.parametrize(
    "before, after, verdict",
    [
        (0.66, 0.66, "same"),
        (0.66, 0.8, "yes"),
        (0.9, 1.2, "no"),
        (1.3, 1.1, "yes"),
        (float("nan"), float("nan"), ""),
    ],
)
def test_closer_to_1(before, after, verdict):
    assert fst.closer_to_1(before, after) == verdict


def test_seeds_apart_by_hand(tmp_path, monkeypatch):
    """Slopes 0.8, 0.8, 0.8 and 0.7 with one K: e^(0.1 * 10) = 2.72 times apart at x = 10,
    and at x = 10 + ln(1000) / 0.775 = 18.91, e^1.891 = 6.63 times."""
    monkeypatch.setattr(fst, "DATABASES", {"ecoli": "E. coli"})
    for seed, slope in enumerate((0.8, 0.8, 0.8, 0.7), start=1):
        write_seed(tmp_path, seed, APART if seed == 4 else EQUAL)
        path = tmp_path / f"ecoli.seed{seed}.fit.csv"
        path.write_text(f"x,r_database,k\n0.0,{slope},0.01\n")
    row = ("HP", "E. coli", "0.700", "0.800", "2.72", "6.63", 1)
    assert fst.seeds([("HP", tmp_path)]) == [row]
