"""plot_ka_survival.py and plot_ka_fit_steps.py on the CSV of an index that uses the closed form."""

import csv
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).parent
FIT = HERE.parent / "docs/images/ka_fit_curves/scope40_database.csv"

sys.path.insert(0, str(HERE))

import plot_ka_survival as survival  # noqa: E402


def closed_form_csv(path, any_line):
    """The SCOPe40 curve as the closed form's CSV; no bin is in the fit without a line."""
    with open(FIT, newline="") as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        row.update(r_database="1", constants_source="closed-form")
        if not any_line:
            row["in_fit"] = "false"
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    return path


def drawn_column(path):
    """The title and legend labels of the one column drawn from `path`."""
    fig, axes = survival.plt.subplots(2, 1)
    survival.draw_column(axes, path, first_column=True)
    title, labels = axes[0].get_title(loc="left"), axes[0].get_legend_handles_labels()[1]
    survival.plt.close(fig)
    return title, labels


def test_fitted_line_keeps_its_error():
    title, labels = drawn_column(FIT)
    assert "±" in title
    assert "score bins the line is fitted on (≥ 30 regions each)" in labels


@pytest.mark.parametrize("any_line", [True, False])
def test_closed_form_has_no_error_bar(tmp_path, any_line):
    title, labels = drawn_column(closed_form_csv(tmp_path / "fit.csv", any_line))
    assert "r_database = 1.000, K" in title and "±" not in title
    assert "closed form: K from the composition, r_database 1" in labels
    assert ("score bins of the fitted line, which is not used" in labels) == any_line


@pytest.mark.parametrize("any_line", [True, False])
def test_fit_steps_refuses_the_closed_form(tmp_path, any_line):
    path = closed_form_csv(tmp_path / "fit.csv", any_line)
    out = tmp_path / "steps.png"
    done = subprocess.run(
        [sys.executable, HERE / "plot_ka_fit_steps.py", path, "-o", out],
        capture_output=True, text=True, check=False,
    )  # fmt: skip
    assert done.returncode == 1 and "Traceback" not in done.stderr and not out.exists()
