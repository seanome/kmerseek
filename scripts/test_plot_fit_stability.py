"""What plot_fit_stability.py reads from the table of fits, and what it draws."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))

import plot_fit_stability as pfs  # noqa: E402

HEADER = "setting\tdatabase\tseed\tr_database\tr_A\tr_B\tratio\twarning\n"


def write(tmp_path, *rows):
    path = tmp_path / "fits.tsv"
    path.write_text(HEADER + "".join(row + "\n" for row in rows))
    return path


def test_every_fitted_row_is_drawn_and_the_rest_counted(tmp_path):
    path = write(
        tmp_path,
        "HP\tE. coli\t1\t0.946\t0.966\t0.896\t1.04\tno",
        "protein20\tyeast\t2\t0.8\t1.1\t0.4\t1.4e-05\tyes",
        "protein20\tyeast\t3\t0.7\t0.8\t\t\tnot computed",
    )
    rows, left_out = pfs.read_fits(path)
    assert (len(rows), left_out) == (2, 1)
    _, left, right = pfs.draw(rows, pfs.pf.OKABE_ITO)

    def points(ax):
        scatters = [c for c in ax.collections if type(c).__name__ == "PathCollection"]
        return [tuple(p) for c in scatters for p in c.get_offsets().tolist()]

    # Half A, half B, all proteins; the second setting sits 1 + 2.2 below the first.
    assert points(left) == [
        (0.966, 0.0),
        (1.1, 3.2),
        (0.896, 0.0),
        (0.4, 3.2),
        (0.946, 0.0),
        (0.8, 3.2),
    ]
    # Warned first, then not warned.
    assert points(right) == [(1 / 1.4e-05, 3.2), (1.04, 0.0)]


def test_fold_is_the_same_either_way_round():
    assert pfs.fold(0.5) == pfs.fold(2.0) == 2.0


def test_a_full_slope_is_outside_only_beyond_both_halves():
    row = {"r_A": 0.937, "r_B": 0.953}
    slopes = (0.896, 0.937, 0.94, 0.953, 0.96)
    outside = [pfs.outside_halves({**row, "r_database": r}) for r in slopes]
    assert outside == [True, False, False, False, True]


def test_an_unknown_setting_is_refused(tmp_path):
    path = write(tmp_path, "hp_lehninger2\tE. coli\t1\t0.9\t0.9\t0.9\t1\tno")
    with pytest.raises(ValueError, match="no place for hp_lehninger2"):
        pfs.read_fits(path)
