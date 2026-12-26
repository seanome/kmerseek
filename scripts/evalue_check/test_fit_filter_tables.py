"""Known answers for fit_filter_tables.py, on made-up counts laid out as run_checks.sbatch does."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))

import fit_filter_tables as tables  # noqa: E402

HEADER = "class\tcutoff\tgroup\tqueries\tpairs\texpected\tfound_over_expected\n"


def write_results(root, ratio, databases=("ecoli", "yeast")):
    """Every search of one setting at E <= 10 and 4 queries, `ratio` times the promise."""
    root.mkdir(parents=True)
    for database in databases:
        for _, name, pair_class in tables.kinds(database):
            row = f"{pair_class}\t10.0\tpooled\t4\t{ratio * 40:.0f}\t40\t{ratio:.4f}\n"
            (root / f"{name}.tsv").write_text(HEADER + row)


def test_closer_to_one_is_judged_before_rounding():
    assert tables.verdict(0.874, 0.876) == "yes"
    assert tables.verdict(0.9, 1.2) == "no"
    assert tables.verdict(0.9, 0.9) == "same"


def test_before_after_reads_the_chosen_filter(tmp_path):
    write_results(tmp_path / "before" / "gbmr4", 0.8)
    write_results(tmp_path / "filter2" / "gbmr4", 1.3)
    rows, moved, readings = tables.before_after(tmp_path, "before", {"gbmr4": 2})
    # Five searches on E. coli and four on yeast, one cutoff and one group each.
    assert len(rows) == 9
    assert rows[0] == (
        *("gbmr4", "E. coli", "shuffled yeast", "10", "pooled"),
        *(4, 32, "0.80", 52, "1.30", "no"),
    )
    assert moved == {"yes": 0, "no": 9, "same": 0}
    assert {(now, was) for now, _, was in readings} == {(1.3, 0.8)}
    summary = tables.summarize(rows, moved, readings)
    assert "gbmr4, E. coli: 0, 5, 0\n" in summary
    assert "Rows above 1.25 after: 9, of which 9 were not above it before." in summary


def test_missing_search_is_an_error(tmp_path):
    write_results(tmp_path / "before" / "gbmr4", 0.8)
    write_results(tmp_path / "filter2" / "gbmr4", 0.9, databases=("ecoli",))
    with pytest.raises(FileNotFoundError):
        tables.before_after(tmp_path, "before", {"gbmr4": 2})
