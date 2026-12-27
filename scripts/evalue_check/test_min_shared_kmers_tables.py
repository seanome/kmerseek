"""Known answers for min_shared_kmers_tables.py, on made-up counts laid out as run_checks.sbatch
does."""

import re
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))

import min_shared_kmers_tables as tables  # noqa: E402
from alphabet_order import ORDER  # noqa: E402

HEADER = "class\tcutoff\tgroup\tqueries\tpairs\texpected\tfound_over_expected\n"


def write_run(folder, ratio, database="ecoli", fit=True):
    """Every search on one database at E <= 1 and 40 queries, `ratio` times the promise."""
    folder.mkdir(parents=True, exist_ok=True)
    for _, name, pair_class in tables.searches(database):
        row = f"{pair_class}\t1.0\tpooled\t40\t{ratio * 40:.0f}\t40\t{ratio:.4f}\n"
        (folder / f"{name}.tsv").write_text(HEADER + row)
    if fit:
        (folder / f"{database}.fit.csv").write_text("k,r_database\n0.0000123,0.5\n")
        (folder / f"{database}.index.log").write_text("fitted now\n")
    else:
        (folder / f"{database}.index.log").write_text("no line; nothing stored.\n")


def test_closer_to_one_is_judged_before_rounding():
    assert tables.verdict(0.874, 0.876) == "2"
    assert tables.verdict(0.9, 1.2) == "1"
    assert tables.verdict(0.9, 0.9) == "same"
    assert tables.verdict(0.9, 1.1) == "same"
    assert tables.verdict(float("nan"), 0.9) == "no queries"


def test_setting_reads_seed_and_scaled():
    assert tables.setting(Path("hp_lehninger2.k19")) == (
        *("hp_lehninger2", 19, 1, 1, 200),
    )
    name = Path("hp_lehninger_hpc3.k10.seed2.scaled10.queries5000")
    assert tables.setting(name) == (*("hp_lehninger_hpc3", 10, 2, 10, 5000),)
    with pytest.raises(ValueError):
        tables.setting(Path("gbmr4"))


def test_label_names_the_flag():
    # Of the 5,000 asked for, E. coli gives 4,362: it has no more different sequences.
    assert tables.label("hp_lehninger2", 29, 1, 1, 5000) == (
        "hp_lehninger2, k = 29, --ka-queries 5000"
    )


def test_readings_and_summary(tmp_path):
    folder = tmp_path / "gbmr4.k10"
    write_run(folder / "pairs1", 0.8)
    write_run(folder / "pairs2", 1.3, fit=False)
    rows = tables.readings(folder)
    assert len(rows) == 4
    assert rows[0] == (
        *(
            "gbmr4",
            10,
            1,
            1,
            200,
            "E. coli",
            "shuffled E. coli",
            1.0,
            "pooled",
            40,
            40.0,
        ),
        *(32, 0.8, 52, 1.3, "1"),
    )
    assert tables.summary(folder, rows) == [
        ("gbmr4, k = 10", "E. coli", 0, 4, 0, "0.80", "1.30", "yes", "no")
    ]
    assert tables.fits(folder) == [
        ("gbmr4, k = 10", "E. coli", "1", "1.23e-05", "0.500"),
        ("gbmr4, k = 10", "E. coli", "2", "no fit stored", ""),
    ]


def test_no_results_leaves_the_tables_alone(tmp_path):
    (tmp_path / "results").mkdir()
    (tmp_path / "summary.md").write_text("the committed table\n")
    run = subprocess.run(
        [sys.executable, tables.__file__, tmp_path / "results", "--out", tmp_path],
        capture_output=True,
        text=True,
    )
    assert run.returncode == 1 and "holds no results" in run.stderr
    assert (tmp_path / "summary.md").read_text() == "the committed table\n"


def test_missing_search_is_an_error(tmp_path):
    folder = tmp_path / "gbmr4.k10"
    write_run(folder / "pairs1", 0.8)
    with pytest.raises(FileNotFoundError):
        tables.readings(folder)


def test_database_with_one_of_the_two_fits_is_an_error(tmp_path):
    folder = tmp_path / "gbmr4.k10"
    write_run(folder / "pairs1", 0.8)
    write_run(folder / "pairs2", 0.8)
    write_run(folder / "pairs2", 0.8, database="yeast")
    with pytest.raises(FileNotFoundError, match="pairs1"):
        tables.readings(folder)


def test_rows_must_match(tmp_path):
    folder = tmp_path / "gbmr4.k10"
    write_run(folder / "pairs1", 0.8)
    write_run(folder / "pairs2", 0.8)
    (folder / "pairs2" / "ecoli.sub8.shuffled.on.ecoli.tsv").write_text(
        HEADER + "all\t10.0\tpooled\t40\t1\t400\t0.0025\n"
    )
    with pytest.raises(ValueError, match="other rows"):
        tables.readings(folder)


def test_alphabet_order_lists_every_alphabet_once():
    source = (Path(__file__).parents[2] / "src/rust/alphabets.rs").read_text()
    moltypes = re.findall(r'Self::\w+ => "(\w+)",', source)
    assert len(set(moltypes)) == 24
    assert sorted(ORDER) == sorted(set(moltypes))


def test_settings_are_sorted_by_alphabet_then_k():
    names = ["cys2.k12", "hp_lehninger2.k19", "wwmj5.k11", "protein20.k6", "protein20.k5"]
    folders = sorted(map(Path, names), key=tables.in_order)
    assert [f.name for f in folders] == [names[i] for i in (4, 3, 2, 1, 0)]


def test_unlisted_alphabet_is_an_error():
    with pytest.raises(ValueError, match="nope9 has no place"):
        tables.in_order(Path("nope9.k5"))
