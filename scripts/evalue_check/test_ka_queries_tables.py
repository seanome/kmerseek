"""Known answers for ka_queries_tables.py and plot_ka_queries.py, on made-up counts laid out as
run_checks.sbatch does, so each answer can be done by hand. The committed tables, page and figure of
docs/validation/ka_queries are checked against the committed archive."""

import csv
import itertools
import math
import os
import subprocess
import sys
import tarfile
from pathlib import Path

import matplotlib.pyplot as plt
import pytest
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).parent))
sys.path.insert(0, str(Path(__file__).parents[1]))

import ka_queries_tables as tables  # noqa: E402
import plot_ka_queries as plot  # noqa: E402
from min_shared_kmers_tables import searches  # noqa: E402

SCRIPT = Path(tables.__file__)
COMMITTED = Path(__file__).parents[2] / "docs/validation/ka_queries"
HEADER = "class\tcutoff\tgroup\tqueries\tpairs\texpected\tfound_over_expected\n"
# Pairs found of 40 promised at E <= 1, by number of fitted proteins and draw.
FEW, MANY = (8, 20, 32), (30, 34, 38)


@pytest.fixture(autouse=True)
def own_matplotlib_state():
    with plt.rc_context():
        yield
    plt.close("all")


def write_run(results, size, draw, pairs, database="ecoli", asked=None, queries=40, k=10):
    folder = results / f"gbmr4.k{k}.q{size}.s{draw}"
    folder.mkdir(parents=True, exist_ok=True)
    for _, name, pair_class in searches(database):
        # The rounded last column and the "under 150" row must not be used.
        text = f"{pair_class}\t1.0\tpooled\t{queries}\t{pairs}\t40\t9\n"
        # The other two cutoffs always find what they promise.
        for cutoff in ("10.0", "0.1"):
            text += f"{pair_class}\t{cutoff}\tpooled\t{queries}\t40\t40\t9\n"
        text += f"{pair_class}\t1.0\tunder 150\t10\t10\t10\t1\n"
        (folder / f"{name}.tsv").write_text(HEADER + text)
    (folder / f"{database}.settings.txt").write_text(
        f"ALPHABET=gbmr4\nKSIZE={k}\nINDEX_ARGS=--ka-queries {asked or size} --ka-seed {draw}\n"
        f"SEARCH_ARGS=\nDATABASE={database}\nsha256=abc  -\nscripts=def\n"
    )
    row = "{},{},0.7208,0.000953,{},0.5,2\n"
    (folder / f"{database}.fit.csv").write_text(
        "x,in_fit,r_database,k,n_queries,bin_width,min_shared_kmers\n"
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
    # four searches on E. coli, three cutoffs, two numbers of proteins
    assert len(lines) == 1 + 4 * 3 * 2
    lines = [lines[0], *(line for line in lines if line.split("\t")[4] == "1.0")]
    # 8, 20 and 32 of 40 promised pairs: 0.2, 0.5, 0.8
    assert lines[1].split("\t") == [
        *("gbmr4", "10", "E. coli", "shuffled E. coli", "1.0", "200", "40", "40.0"),
        *("8 20 32", "0.2000 0.5000 0.8000", "0.5000", "0.6000"),
    ]
    assert "30 34 38\t0.7500 0.8500 0.9500\t0.8500\t0.2000" in lines[2]
    # At E <= 1 the distances from 1 are (0.8 + 0.5 + 0.2) / 3 = 0.5 and (0.25 + 0.15 + 0.05) / 3
    # = 0.15, at the other two cutoffs 0. So the average is a third, and the median spread 0.
    row = "| `gbmr4`, 10 | E. coli | 12 | 0.000 | 0.000 | 0.167 | 0.050 | **no**, yes, yes |"
    assert row in done.stdout
    assert "| 0.000 → 0.000 | 0.500 → 0.150 | 0.000 → 0.000 |" in done.stdout
    # Draw 1 alone: 0.8 / 3 and 0.25 / 3
    assert "| `gbmr4`, 10 | 0.267, 0.167, 0.067 | 0.083, 0.050, 0.017 |" in done.stdout
    fits = (tmp_path / "out/fits.tsv").read_text().splitlines()
    assert len(fits) == 1 + 6
    # K in full from fit.csv, not the 0.0010 of the log; the last bin starts at 11.5
    assert fits[1] == "gbmr4\t10\tE. coli\t200\t1\t0.721\t0.000953\t8.5\t12.0\t12.0\t2"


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


def change(tmp_path, name, old, new, folders="*"):
    """Replace text in one file of the runs, after checking that it is there."""
    for path in (tmp_path / "results").glob(f"{folders}/{name}"):
        text = path.read_text(encoding="utf-8")
        assert old in text
        path.write_text(text.replace(old, new), encoding="utf-8")


@pytest.mark.parametrize(
    ("name", "old", "new", "words"),
    [
        ("ecoli.settings.txt", "SEARCH_ARGS=", "SEARCH_ARGS=--min-shared-kmers 1", "SEARCH_ARGS"),
        ("ecoli.settings.txt", "DATABASE=ecoli", "DATABASE=yeast", "DATABASE=yeast"),
        ("ecoli.settings.txt", "scripts=def", "scripts=other", "binaries or scripts"),
        ("ecoli.index.log", "fit on x", "line on x", "does not say which scores were fitted"),
        ("ecoli.fit.csv", "true", "false", "no bin in the fit"),
    ],
)
def test_one_run_made_another_way(tmp_path, name, old, new, words):
    write_all(tmp_path / "results")
    change(tmp_path, name, old, new, folders="gbmr4.k10.q200.s1")
    refused(tmp_path, words)


@pytest.mark.parametrize("old", ["0.1\tpooled", "pooled"])
def test_row_missing_from_every_run(tmp_path, old):
    write_all(tmp_path / "results")
    change(tmp_path, "*.tsv", old, old.replace("pooled", "gone"))
    refused(tmp_path, "not every run has this row")


def test_nothing_promised(tmp_path):
    write_all(tmp_path / "results")
    change(tmp_path, "*.tsv", "\t40\t9\n", "\t0\t9\n")
    refused(tmp_path, "no pairs are promised")


def test_fit_without_a_start_of_relatives(tmp_path):
    write_all(tmp_path / "results")
    change(tmp_path, "ecoli.index.log", ", relatives from x 12.0", "")
    assert run_script(tmp_path / "results", tmp_path / "out").returncode == 0
    fits = (tmp_path / "out/fits.tsv").read_text().splitlines()
    assert all(line.split("\t")[9] == "not found" for line in fits[1:])


def test_output_that_is_not_utf8(tmp_path, monkeypatch):
    write_all(tmp_path / "results")
    monkeypatch.setenv("PYTHONIOENCODING", "ascii")
    assert "E ≤ 1 " in run_script(tmp_path / "results", tmp_path / "out").stdout


@pytest.mark.parametrize("species", ["ecoli", "yeast"])
def test_committed_tables_and_page_are_what_the_archive_gives(tmp_path, species):
    with tarfile.open(COMMITTED / "results.tar.xz") as archive:
        archive.extractall(tmp_path / "results", filter="data")
    databases = ("--databases", species, f"{species}.random_db")
    done = run_script(tmp_path / "results", tmp_path / "out", *databases)
    assert done.returncode == 0, done.stderr
    for name in ("readings.tsv", "fits.tsv"):
        assert (tmp_path / "out" / name).read_bytes() == (COMMITTED / species / name).read_bytes()
    page = (COMMITTED / "README.md").read_text(encoding="utf-8")
    checks, parts, draws = done.stdout.split("\n\n")
    assert checks.splitlines()[0] in page
    shown = [checks, parts, draws] if species == "ecoli" else [checks]
    for row in [row for table in shown for row in table.splitlines()[2:]]:
        assert row in page


def test_committed_archive_holds_no_account_name_or_attributes():
    with tarfile.open(COMMITTED / "results.tar.xz") as archive:
        for member in archive:
            assert (member.uname, member.gname, member.pax_headers) == ("", "", {})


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


def style(line):
    return line.get_marker(), line.get_color(), line.get_markerfacecolor()


# marker of the species; colour and fill of the number of proteins
SPECIES = {"E. coli": ("ecoli", "o"), "yeast": ("yeast", "s")}
LOOKS = {"200": ("#CC79A7", "#CC79A7"), "1000": ("#009E73", "white")}


def drawn_readings(database):
    with open(COMMITTED / SPECIES[database][0] / "readings.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if (r["database"], r["queries"], r["cutoff"]) == (database, "shuffled E. coli", "1.0"):
                yield r, [float(x) for x in r["draws"].split()]


def limits(ax, xy):
    return [(line.get_data()[xy][0], line.get_linestyle()) for line in ax.lines[:2]]


def test_rows_of_the_committed_figure():
    a, b, *_ = plot.figure(COMMITTED).axes
    labels = dict(zip(a.get_yticks(), [t.get_text() for t in a.get_yticklabels()], strict=True))
    for ax, database in ((a, "E. coli"), (b, "yeast")):
        assert ax.get_title() == f"{database} database"
        assert ax.get_xlabel() == "pairs found / pairs promised at E ≤ 1"
        assert limits(ax, 0) == [(1, "-"), (1.25, "--")]
        rows = list(drawn_readings(database))
        assert len(rows) == len(ax.lines) - 2 == 6
        for (r, values), line in zip(rows, ax.lines[2:], strict=True):
            n = r["fitted_proteins"]
            assert list(line.get_xdata()) == values
            assert style(line) == (SPECIES[database][1], *LOOKS[n])
            # Draws 1, 2, 3 from top to bottom, around the row's label
            first, middle, last = ax.transData.transform(line.get_xydata())[:, 1]
            assert first > middle > last
            assert labels[line.get_ydata()[1]] == f"{r['alphabet']}, k = {r['k']}: {int(n):,}"


def test_scores_of_the_committed_figure():
    fig = plot.figure(COMMITTED)
    fig.canvas.draw()
    expected, found = [], []
    for database, (folder, marker) in SPECIES.items():
        with open(COMMITTED / folder / "fits.tsv", encoding="utf-8") as f:
            low = {(r["alphabet"], r["fitted_proteins"], r["draw"]): float(r["lowest_score"])
                   for r in csv.DictReader(f, delimiter="\t")
                   if r["database"] == database}  # fmt: skip
        for r, values in drawn_readings(database):
            n = r["fitted_proteins"]
            for draw, y in enumerate(values, 1):
                x = low[r["alphabet"], n, str(draw)]
                expected.append((f"{r['alphabet']}, k = {r['k']}", marker, *LOOKS[n], x, y))
    for ax in fig.axes[2:]:
        assert ax.get_xlabel() == "lowest score fitted (nats)"
        assert limits(ax, 1) == [(1, "-"), (1.25, "--")]
        places = []
        for line in ax.lines[2:]:
            (x, y), = line.get_xydata()  # fmt: skip
            found.append((ax.get_title(), *style(line), x, y))
            # Where the mark is seen, after being moved aside: nearest to its own score.
            place = line.get_transform().transform((x, y))
            assert abs(ax.transData.inverted().transform(place)[0] - x) < 0.25
            places.append(place * 72 / fig.dpi)
        # No mark hides another: their middles are more than a mark's width, 3 points, apart.
        assert min(math.dist(p, q) for p, q in itertools.combinations(places, 2)) > 3
    assert sorted(found) == sorted(expected)
    assert len(expected) == 36


def test_legend_of_the_committed_figure():
    legend = plot.figure(COMMITTED).legends[0]
    assert [t.get_text() for t in legend.get_texts()] == [
        "fitted on 200 database proteins, the default",
        "fitted on 1,000 database proteins",
        "E. coli database",
        "yeast database",
        "1: found = promised",
        "1.25: the limit set for this work",
    ]
    keys = legend.findobj(Line2D)
    assert [style(k) for k in keys[:4]] == [(m, *LOOKS[n]) for n in ("200", "1000") for m in "os"]
    assert [k.get_marker() for k in keys[4:6]] == ["o", "s"]
    assert [k.get_linestyle() for k in keys[6:]] == ["-", "--"]
    for alphabet in ("funcgroups8", "gbmr4", "hp_lehninger2"):
        assert f"\n{alphabet}: " in legend.get_title().get_text()


def test_same_figure_with_and_without_a_backend_named(tmp_path):
    files = []
    for name, backend in (("a", {}), ("b", {"MPLBACKEND": "Agg"})):
        env = {k: v for k, v in os.environ.items() if k != "MPLBACKEND"} | backend
        command = [sys.executable, plot.__file__, COMMITTED, "--out", tmp_path / name / "fig"]
        subprocess.run(command, check=True, capture_output=True, env=env)
        paths = [tmp_path / name / f"fig.{ext}" for ext in ("pdf", "svg", "png")]
        files.append([path.read_bytes() for path in paths])
    assert files[0] == files[1]
