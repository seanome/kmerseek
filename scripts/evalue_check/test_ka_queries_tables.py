"""Known answers for ka_queries_tables.py and plot_ka_queries.py, on made-up counts laid out as
run_checks.sbatch does, so each answer can be done by hand."""

import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
sys.path.insert(0, str(Path(__file__).parents[1]))

import ka_queries_tables as tables  # noqa: E402
import plot_ka_queries as plot  # noqa: E402
import pubfig as pf  # noqa: E402
from min_shared_kmers_tables import searches  # noqa: E402

SCRIPT = Path(tables.__file__)
HEADER = "class\tcutoff\tgroup\tqueries\tpairs\texpected\tfound_over_expected\n"
# Pairs found of 40 promised at E <= 1, by number of fitted proteins and draw.
FEW, MANY = (8, 20, 32), (30, 34, 38)


def write_run(results, size, draw, pairs, database="ecoli", asked=None, queries=40, k=10):
    folder = results / f"gbmr4.k{k}.q{size}.s{draw}"
    folder.mkdir(parents=True, exist_ok=True)
    for _, name, pair_class in searches(database):
        # The rounded last column and the "under 150" row must not be used.
        text = f"{pair_class}\t1.0\tpooled\t{queries}\t{pairs}\t40\t9\n"
        text += f"{pair_class}\t1.0\tunder 150\t10\t10\t10\t1\n"
        (folder / f"{name}.tsv").write_text(HEADER + text)
    (folder / f"{database}.settings.txt").write_text(
        f"ALPHABET=gbmr4\nKSIZE={k}\nINDEX_ARGS=--ka-queries {asked or size} --ka-seed {draw}\n"
        "sha256=abc  -\n"
    )
    row = "{},{},0.7208,0.000953,{},0.5\n"
    (folder / f"{database}.fit.csv").write_text(
        "x,in_fit,r_database,k,n_queries,bin_width\n"
        + "".join(
            row.format(x, str(8 < x < 12).lower(), asked or size) for x in (7.5, 8.5, 11.5, 12)
        )
    )
    (folder / f"{database}.index.log").write_text(
        "fitted now: K 0.0010, fit on x 8.5..12.0, relatives from x 12.0, rms 0.1\n"
    )
    return folder


def write_all(results, database="ecoli", **options):
    for size, counts in ((200, FEW), (1000, MANY)):
        for draw, pairs in enumerate(counts, 1):
            write_run(results, size, draw, pairs, database, **options)


def run_script(results, out, *more):
    command = [sys.executable, SCRIPT, results, "--out", out, "--databases", "ecoli", *more]
    return subprocess.run(command, capture_output=True, text=True, encoding="utf-8")


def reading(few, many):
    return {(size, d): v for size, row in ((200, few), (1000, many)) for d, v in enumerate(row, 1)}


def test_tables_from_run_folders(tmp_path):
    write_all(tmp_path / "results")
    done = run_script(tmp_path / "results", tmp_path / "out")
    assert done.returncode == 0, done.stderr
    lines = (tmp_path / "out/readings.tsv").read_text(encoding="utf-8").splitlines()
    assert len(lines) == 1 + 4 * 2  # four searches on E. coli, two numbers of proteins
    # 8, 20 and 32 of 40 promised pairs: 0.2, 0.5, 0.8
    assert lines[1].split("\t") == [
        *("gbmr4", "10", "E. coli", "shuffled E. coli", "1.0", "200", "40", "40.0"),
        *("8 20 32", "0.2000 0.5000 0.8000", "0.5000", "0.6000"),
    ]
    assert "30 34 38\t0.7500 0.8500 0.9500\t0.8500\t0.2000" in lines[2]
    # Distances from 1: (0.8 + 0.5 + 0.2) / 3 and (0.25 + 0.15 + 0.05) / 3
    assert "| `gbmr4`, 10 | 4 | 0.600 | 0.200 | 0.500 | 0.150 | yes | yes | 0 |" in done.stdout
    fits = (tmp_path / "out/fits.tsv").read_text().splitlines()
    assert len(fits) == 1 + 6
    # K in full from fit.csv, not the 0.0010 of the log; the last bin starts at 11.5
    assert fits[1] == "gbmr4\t10\tE. coli\t200\t1\t0.721\t0.000953\t8.5\t12.0\t12.0"


def refused(tmp_path, words):
    """The script stops with these words and leaves the tables alone."""
    out = tmp_path / "out"
    out.mkdir()
    for name in ("readings.tsv", "fits.tsv"):
        (out / name).write_text("old\n")
    done = run_script(tmp_path / "results", out)
    assert done.returncode != 0
    assert words in done.stderr
    assert [p.read_text() for p in sorted(out.iterdir())] == ["old\n"] * 2


def test_no_results(tmp_path):
    (tmp_path / "results").mkdir()
    refused(tmp_path, "holds no results")


@pytest.mark.parametrize("missing", ["s3", "q1000"])
def test_missing_draws(tmp_path, missing):
    results = tmp_path / "results"
    write_all(results)
    (tmp_path / "away").mkdir()
    for folder in [p for p in results.iterdir() if missing in p.name]:
        folder.rename(tmp_path / "away" / folder.name)
    refused(tmp_path, "only draws")


@pytest.mark.parametrize("name", ["gbmr4.k10.q500.s1", "gbmr4.k10.q200.s4", "gbmr4.k10.seed2"])
def test_folder_that_is_no_run_of_this_test(tmp_path, name):
    write_all(tmp_path / "results")
    (tmp_path / "results" / name).mkdir()
    refused(tmp_path, "not ALPHABET.kK.qN.sD")


def test_folder_name_must_say_what_was_fitted(tmp_path):
    write_all(tmp_path / "results")
    write_run(tmp_path / "results", 1000, 1, 30, asked=200)
    refused(tmp_path, "INDEX_ARGS=--ka-queries 200 --ka-seed 1, not --ka-queries 1000")


def test_fit_must_use_the_proteins_asked_for(tmp_path):
    write_all(tmp_path / "results")
    fit = tmp_path / "results/gbmr4.k10.q1000.s1/ecoli.fit.csv"
    fit.write_text(fit.read_text().replace(",1000,", ",900,"))
    refused(tmp_path, "fitted on 900 proteins")


def test_other_queries_in_one_run(tmp_path):
    write_all(tmp_path / "results")
    write_run(tmp_path / "results", 1000, 1, 30, queries=20)
    refused(tmp_path, "different queries")


def test_other_binary_in_one_run(tmp_path):
    write_all(tmp_path / "results")
    path = tmp_path / "results/gbmr4.k10.q200.s1/ecoli.settings.txt"
    path.write_text(path.read_text().replace("abc", "abd"))
    refused(tmp_path, "different kmerseek binaries")


def test_run_without_a_fit(tmp_path):
    write_all(tmp_path / "results")
    (tmp_path / "results/gbmr4.k10.q200.s1/ecoli.no_fit").touch()
    refused(tmp_path, "no fit was stored")


def test_missing_log(tmp_path):
    write_all(tmp_path / "results")
    (tmp_path / "results/gbmr4.k10.q200.s1/ecoli.index.log").unlink()
    refused(tmp_path, "ecoli.index.log")


def test_median_spread_and_mean_distance():
    # Spreads 0.1, 0.2 and 0.9 with 200: median 0.2, mean 0.4. Above 1 counts as distance too.
    c = tables.checks({
        "a": reading([0.9, 0.9, 1.0], [1.0, 1.0, 1.3]),
        "b": reading([0.8, 0.9, 1.0], [1.0, 1.0, 1.3]),
        "c": reading([0.1, 0.9, 1.0], [1.0, 1.0, 1.3]),
    })  # fmt: skip
    assert c[200]["median_spread"] == pytest.approx(0.2)
    assert c[1000]["median_spread"] == pytest.approx(0.3)
    assert not c["closer_together"]
    assert c[200]["distance"] == pytest.approx((0.2 + 0.3 + 1.0) / 9)
    assert c[1000]["distance"] == pytest.approx(0.1)


@pytest.mark.parametrize(("many", "answer"), [(0.85, True), (0.849, False), (1.0, True)])
def test_distance_may_grow_by_exactly_the_limit(many, answer):
    c = tables.checks({"a": reading([0.9] * 3, [many] * 3)})
    assert c["not_further_from_1"] is answer


@pytest.mark.parametrize(
    ("few", "many", "newly"),
    [(1.25, 1.26, True), (1.0, 1.25, False), (1.26, 1.4, False), (1.0, 1.26, True)],
)
def test_newly_above_the_limit(few, many, newly):
    c = tables.checks({"a": reading([few] * 3, [many] * 3)})
    assert c["newly_above"] == (["a"] if newly else [])


def test_average_decides_what_is_above_the_limit():
    c = tables.checks({"a": reading([1.0, 1.0, 1.0], [1.0, 1.0, 1.7])})
    assert c["newly_above"] == []


def write_plot_tables(tmp_path, **yeast):
    for name, options in (("ecoli", {}), ("yeast", yeast)):
        write_all(tmp_path / name / "results", database=name, **options)
        out = tmp_path / "tables" / name
        out.mkdir(parents=True)
        subprocess.run(
            [sys.executable, SCRIPT, out.parents[1] / name / "results", "--out", out]
            + ["--databases", name],
            check=True,
            capture_output=True,
        )
    return tmp_path / "tables"


def test_every_draw_has_its_own_mark(tmp_path):
    pytest.importorskip("matplotlib").use("Agg")
    # On yeast the queries are E. coli proteins too: shuffled E. coli is in both.
    fig = plot.figure(write_plot_tables(tmp_path))
    a, b, c = fig.axes
    for ax in (a, b):
        marks = [xy for line in ax.lines[2:] for xy in line.get_xydata().tolist()]
        assert [round(x, 2) for x, _ in marks] == [0.2, 0.5, 0.8, 0.75, 0.85, 0.95]
        # Each draw is on a line of its own, so equal draws stay visible.
        assert len({y for _, y in marks}) == 6
    assert len(c.lines) == 2 + 12


def test_only_shuffled_e_coli_at_1_is_drawn(tmp_path):
    row = "gbmr4\t10\tE. coli\t{}\t{}\t200\t{}\n"
    (tmp_path / "readings.tsv").write_text(
        "alphabet\tk\tdatabase\tqueries\tcutoff\tfitted_proteins\tdraws\n"
        + row.format("shuffled E. coli", "1.0", "0.1 0.2 0.3")
        + row.format("shuffled E. coli", "0.1", "0.4 0.4 0.4")
        + row.format("shuffled yeast", "1.0", "0.5 0.5 0.5"),
        encoding="utf-8",
    )
    assert plot.readings(tmp_path, "E. coli") == {("gbmr4", 10, 200): [0.1, 0.2, 0.3]}


def test_equal_marks_are_moved_apart():
    points = [(10.0, 0.0, 1000, "E. coli")] * 2 + [(10.0, 0.5, 200, "E. coli")]
    assert [p[-1] for p in plot.side_by_side(points)] == [-0.5, 0.5, 0.0]


def test_species_with_other_settings_are_refused(tmp_path):
    with pytest.raises(ValueError, match="same alphabets and k"):
        plot.figure(write_plot_tables(tmp_path, k=12))


def test_other_species_and_values_off_the_axis_are_refused(tmp_path):
    folder = write_plot_tables(tmp_path) / "ecoli"
    with pytest.raises(ValueError, match="no readings on yeast"):
        plot.readings(folder, "yeast")
    path = folder / "readings.tsv"
    path.write_text(path.read_text(encoding="utf-8").replace("0.9500", "1.4000"), encoding="utf-8")
    with pytest.raises(ValueError, match="not be on the axis"):
        plot.readings(folder, "E. coli")


def test_save_keeps_a_dot_in_the_name(tmp_path):
    fig, _ = pf.figure()
    for name in ("check_v0.6.1", "check_v0.6.2", "plain.svg"):
        pf.save(fig, tmp_path / name, formats=("svg",))
    names = sorted(p.name for p in tmp_path.iterdir())
    assert names == ["check_v0.6.1.svg", "check_v0.6.2.svg", "plain.svg"]
