"""What pubfig.save names its files, and that saving twice gives the same file."""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pytest

sys.path.insert(0, str(Path(__file__).parent))

import pubfig as pf  # noqa: E402


@pytest.fixture
def fig():
    with plt.rc_context():
        pf.use_style()
        fig, ax = pf.figure()
        ax.plot([0, 1], [0, 1], marker="o")
        yield fig
    plt.close(fig)


@pytest.mark.parametrize(
    ("given", "written"),
    [
        ("check_v0.6.1", "check_v0.6.1.svg"),
        ("plain.svg", "plain.svg"),
        ("plain.PDF", "plain.svg"),
        ("photo.jpg", "photo.svg"),
    ],
)
def test_only_an_image_extension_is_replaced(tmp_path, fig, given, written):
    pf.save(fig, tmp_path / given, formats=("svg",))
    assert [p.name for p in tmp_path.iterdir()] == [written]


def test_saving_twice_gives_the_same_files(tmp_path, fig):
    for name in ("a", "b"):
        pf.save(fig, tmp_path / name / "fig")
    for ext in ("pdf", "svg", "png"):
        a, b = ((tmp_path / name / f"fig.{ext}").read_bytes() for name in ("a", "b"))
        assert a == b


def test_format_without_a_date_setting(tmp_path, fig):
    pf.save(fig, tmp_path / "a", formats=("jpg",))
    assert (tmp_path / "a.jpg").stat().st_size > 0
