"""What plot_fit_stability.py reads from the table of fits."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))

import plot_fit_stability as pfs  # noqa: E402

HEADER = "setting\tdatabase\tseed\tr_A\tr_B\tratio\tslope gap\n"


def write(tmp_path, *rows):
    path = tmp_path / "fits.tsv"
    path.write_text(HEADER + "".join(row + "\n" for row in rows))
    return path


def test_every_fitted_row_is_drawn_and_the_rest_counted(tmp_path):
    path = write(
        tmp_path,
        "HP\tE. coli\t1\t0.966\t0.896\t1.04\t0.07",
        "protein20\tyeast\t2\t1.1\t0.4\t1.4e-05\t0.7",
        "protein20\tyeast\t3\t0.8\t\t\t",
    )
    rows, left_out = pfs.read_fits(path)
    assert (len(rows), left_out) == (2, 1)
    _, left, right = pfs.draw(rows, pfs.pf.OKABE_ITO)
    for ax in (left, right):
        assert sum(len(c.get_offsets()) for c in ax.collections) == 2


def test_fold_is_the_same_either_way_round():
    assert pfs.fold(0.5) == pfs.fold(2.0) == 2.0


def test_an_unknown_setting_is_refused(tmp_path):
    path = write(tmp_path, "hp_lehninger2\tE. coli\t1\t0.9\t0.9\t1\t0")
    with pytest.raises(ValueError, match="no mark for hp_lehninger2"):
        pfs.read_fits(path)
