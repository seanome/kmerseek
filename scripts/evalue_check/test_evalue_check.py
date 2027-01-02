"""Known answers for the scripts that count chance pairs. Sequences are cut from the
ribonuclease test proteins of tests/testdata/fasta."""

import gzip
import math
import os
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))

import found_over_expected as foe  # noqa: E402
import make_queries as mq  # noqa: E402
import alphabet_order  # noqa: E402
import at_each_score  # noqa: E402
import choose_per_ksize  # noqa: E402
import choose_settings  # noqa: E402
import plot_formula_vs_fitted  # noqa: E402
import plot_per_ksize  # noqa: E402
import step_average  # noqa: E402

FASTA = (
    HERE.parents[1]
    / "tests/testdata/fasta/ribonuclease_125_entries_uniprotkb_2026_09_17.fasta.gz"
)


@pytest.fixture(scope="module")
def proteins(tmp_path_factory):
    path = tmp_path_factory.mktemp("fasta") / "ribonucleases.fasta"
    path.write_bytes(gzip.decompress(FASTA.read_bytes()))
    return mq.read_fasta(path)


def test_query_sets_keep_records_and_lengths(proteins):
    sets = mq.query_sets(proteins)
    assert len(proteins) == 125
    assert [len(sets[e]) for e in sets] == [125, 16, 16, 16, 16, 125]
    assert sets[".sub8"][1] == proteins[8]
    for ending in (".sub8.shuffled", ".sub8.random", ".sub8.reversed"):
        assert [(h, len(s)) for h, s in sets[ending]] == [
            (h, len(s)) for h, s in sets[".sub8"]
        ]
    for (_, real), (_, made) in zip(sets[".sub8"], sets[".sub8.shuffled"]):
        assert Counter(made) == Counter(real) and made != real
    assert sets[".sub8.reversed"][0][1] == proteins[0][1][::-1]


def test_query_sets_repeat(proteins):
    assert mq.query_sets(proteins) == mq.query_sets(proteins)


def test_three_pairs_from_four_queries():
    assert foe.found_over_expected(3, 1.0, 4) == 0.75


def test_length_groups_split_at_150_300_500():
    assert [foe.length_group(n) for n in (149, 150, 299, 300, 499, 500)] == [
        "under 150", "150 to 299", "150 to 299", "300 to 499", "300 to 499", "500 and more",
    ]  # fmt: skip


def rows(*hits):
    return [dict(zip(("query_name", "target_name", "region_evalue"), h)) for h in hits]


def by_key(table):
    return {row[:3]: row[3:] for row in table}


def test_pair_counts_once_by_its_lowest_evalue(proteins):
    queries = proteins[:4]
    q, t = queries[0][0], proteins[20][0]
    lowest = foe.lowest_evalues(
        rows((q, t, "8"), (q, t, "0.5"), (q, proteins[21][0], "1"))
    )
    result = by_key(foe.table(lowest, queries))
    assert result["all", 10.0, "pooled"] == (4, 2, 40.0, 0.05)
    assert result["all", 1.0, "pooled"] == (4, 2, 4.0, 0.5)
    assert result["all", 0.1, "pooled"] == (4, 0, 0.4, 0.0)


def test_group_counts_its_own_queries(proteins):
    short, long = ("short", proteins[0][1][:100]), ("long", proteins[0][1][:520])
    assert len(long[1]) == 520
    result = by_key(foe.table({("long", "t"): 0.5}, [short, long]))
    assert result["all", 1.0, "under 150"] == (1, 0, 1.0, 0.0)
    assert result["all", 1.0, "500 and more"] == (1, 1, 1.0, 1.0)
    assert result["all", 1.0, "pooled"] == (2, 1, 2.0, 0.5)


def test_own_protein_and_its_copies_are_left_out(proteins):
    sources = proteins[:2]
    copy = ("copy of the first", sources[0][1])
    left_out = foe.own_pairs(mq.reverse(sources), sources, [*proteins, copy])
    first, second = (h for h, _ in sources)
    assert left_out == {(first, first), (first, copy[0]), (second, second)}


def test_classes_and_shares_add_up():
    ids = {"a": {("Pfam", "PF1")}, "b": {("Pfam", "PF2")}, "none": set()}
    query_labels = {"Q1": (ids["a"], True), "Q2": (ids["none"], False)}
    target_labels = {
        "T1": (ids["a"], True),
        "T2": (ids["b"], True),
        "T3": (ids["none"], False),
    }
    labels = foe.Labels(query_labels, target_labels, ["T1", "T2", "T3"])
    assert labels.classify("Q1", "T1") == "annotated"
    assert labels.classify("Q1", "T2") == "unannotated_membrane"
    assert labels.classify("Q1", "T3") == "unannotated_other"
    assert labels.classify("Q2", "T1") == "unannotated_other"
    shares = labels.shares(["Q1", "Q2"])
    assert shares == pytest.approx(
        {"annotated": 1 / 6, "unannotated_membrane": 1 / 6, "unannotated_other": 4 / 6,
         "unannotated": 5 / 6}
    )  # fmt: skip


def test_accession_from_uniprot_header():
    assert foe.accession("sp|A6QQJ8|ZC12A_BOVIN Ribonuclease ZC3H12A") == "A6QQJ8"


def test_command_line(proteins, tmp_path):
    fasta, hits = tmp_path / "q.fasta", tmp_path / "hits.csv"
    mq.write_fasta(fasta, proteins[:4])
    lines = [f'"{proteins[i][0]}","{proteins[i + 20][0]}",0.9' for i in range(3)]
    hits.write_text("\n".join(["query_name,target_name,region_evalue", *lines]) + "\n")
    out = subprocess.run(
        [sys.executable, HERE / "found_over_expected.py", "--hits", hits, "--queries", fasta],
        capture_output=True, text=True, check=True,
    ).stdout  # fmt: skip
    assert "all\t1.0\tpooled\t4\t3\t4.0000\t0.7500" in out.splitlines()


@pytest.mark.parametrize("step", [0.4, 2.1, 2.8])
@pytest.mark.parametrize("offset", [0.0, 0.3, 0.8])
def test_step_reading_of_correct_evalues_is_what_the_formula_gives(step, offset):
    """Scores a step apart with exactly E x 20,000 pairs at or below each possible E-value."""
    evalues = []
    for i in reversed(range(60)):
        evalue = math.exp(-step * (i + offset))
        evalues += [evalue] * (round(evalue * 20_000) - len(evalues))
    average, correct, _ = step_average.step_reading(evalues, 20_000, step)
    assert average / correct == pytest.approx(1, abs=0.01)


def test_step_of_reads_both_kinds_of_log():
    fitted = "r_database 0.914 per nat of lambda S (1 = closed form holds; closed form 0.460 at the"
    assert step_average.step_of(fitted) == pytest.approx(0.914 * 0.460)
    closed = "K 0.9282, r_database 1.000 (stored in the index: closed-form lambda 2.786 at the"
    assert step_average.step_of(closed) == pytest.approx(2.786)


def test_at_each_score_reads_1_for_correct_evalues_of_mixed_steps():
    """Two kinds of region, a third and two thirds of the queries' pairs, steps 0.4 and 2.8."""
    regions, n_queries = [], 30_000
    for step, offset, share in ((0.4, 0.13, 1 / 3), (2.8, 1.9, 2 / 3)):
        for i in range(-8 if step == 2.8 else -40, 60):
            evalue = math.exp(-step * i - offset)
            n = share * n_queries * evalue * -math.expm1(-step)
            regions += [(evalue, step)] * round(n) if evalue <= 17 else []
    wide = at_each_score.width(2.8)
    assert wide == pytest.approx(2.8)
    for low, high in ((1, math.exp(wide)), (math.exp(-wide), 1)):
        _, value, error = at_each_score.reading(regions, n_queries, low, high)
        assert value == pytest.approx(1, abs=0.01)
        assert error < 0.02
    halved = [(e / 2, s) for e, s in regions]
    assert at_each_score.reading(halved, n_queries, math.exp(-wide), 1)[1] == pytest.approx(2, rel=0.02)


def test_region_step_is_x_over_the_raw_score():
    """MNPNEL on MNPNEL in protein20: 6 matches, 25.32 bits, K 0.9282, match chance 0.0542."""
    row = {"region_evalue_source": "ka", "region_pr_same": "0.05417100329761506"}
    x = 25.321237252260026 * math.log(2) + math.log(0.9282)
    assert at_each_score.region_step(row, 1.0) == pytest.approx(x / 6, abs=1e-4)
    assert at_each_score.region_step(row, 0.9) == pytest.approx(0.9 * x / 6, abs=1e-4)
    row["region_evalue_source"] = "run_step"
    assert at_each_score.region_step(row, 0.9) == pytest.approx(2.9156, abs=1e-4)


def test_other_tools_reading_is_one_for_right_evalues():
    """Per query, right E-values are spread evenly: e pairs at or below any e."""
    import other_tools

    queries = [(f"q{i}", "A" * 100) for i in range(200)]
    # ln E in steps of STEP, with the expected number of pairs at each value.
    step, lowest = other_tools.STEP, {}
    for level in range(-12, 13):
        e = math.exp(level * step)
        n = round(200 * e * -math.expm1(-step))
        lowest.update({(f"q{i % 200}", f"{level}.{i}"): e for i in range(n)})
    pooled = next(iter(other_tools.rows(lowest, queries)))
    assert pooled[:2] == ("pooled", 200)
    assert pooled[6] == pytest.approx(1.0, abs=0.06)  # above E = 1
    assert pooled[8] == pytest.approx(1.0, abs=0.06)  # below E = 1


def test_both_messages_of_a_missing_fit_are_known():
    in_search = "  Karlin-Altschul: no fit (mismatch penalty 2, give-up margin 8: 200 calibration"
    in_index = "  NOTE: the index holds no Karlin-Altschul fit for --pr-same-from region-scaled, so"
    fitted = "  Karlin-Altschul: K 0.1797, r_database 0.994 (stored in the index: 200 database"
    assert [at_each_score.has_no_fit(log) for log in (in_search, in_index, fitted)] == [
        True,
        True,
        False,
    ]


def test_settings_are_ranked_within_each_ksize(tmp_path):
    header = "setting\tgroup\treading\tstandard_error\n"
    near, far = "dayhoff6.region-scaled.closed-form.plain", "dayhoff6.region-scaled.fitted.plain"
    tables = []
    for ksize, near_reading, far_reading in (("5", 0.9, 0.5), ("6", 1.3, 0.5)):
        path = tmp_path / f"k{ksize}.tsv"
        rows = [f"{near}\tpooled\t{near_reading}\t0.1\n"] * 3 + [f"{far}\tpooled\t{far_reading}\t0.1\n"]
        path.write_text(header + "".join(rows))
        tables.append(f"{ksize}={path}")
    scores, chosen = tmp_path / "scores.tsv", tmp_path / "chosen.tsv"
    choose_per_ksize.main(scores, chosen, *tables)
    assert len(scores.read_text().splitlines()) == 9
    rows = [line.split("\t") for line in chosen.read_text().splitlines()[1:]]
    # At k = 5 both pass and 0.9 is nearer 1; at k = 6 three readings of 1.3 are one too many above 1.25.
    assert [(r[0], r[2], r[4], r[6]) for r in rows] == [
        ("5", "1", "closed-form", "yes"),
        ("5", "2", "fitted", "yes"),
        ("6", "1", "fitted", "yes"),
        ("6", "2", "closed-form", "no"),
    ]


@pytest.mark.parametrize(("above", "verdict"), [(0, True), (2, True), (3, False)])
def test_two_of_forty_readings_may_be_above_the_limit(above, verdict):
    rows = [{"setting": "gbmr4.a", "group": "pooled", "reading": "1.3", "standard_error": "0.1"}] * above
    rows += [{"setting": "gbmr4.a", "group": "pooled", "reading": "1", "standard_error": "0.1"}] * (40 - above)
    [(_, summary)] = choose_settings.ranked(rows)["gbmr4"]
    assert summary[0] == above
    assert choose_settings.passes(summary[0]) is verdict


def test_the_nearest_passing_setting_comes_first():
    def setting(name, *readings):
        return [
            {"setting": f"gbmr4.{name}", "group": "pooled", "reading": r, "standard_error": "0.1"}
            for r in readings
        ]

    rows = setting("none_above", "0.5", "0.5", "0.5") + setting("three_above", "1.26", "1.26", "1.26")
    rows += setting("two_above", "1.3", "1.3", "1")
    assert [name for name, _ in choose_settings.ranked(rows)["gbmr4"]] == [
        "gbmr4.two_above",
        "gbmr4.none_above",
        "gbmr4.three_above",
    ]


def test_every_ksize_from_human_to_swissprot_has_a_row():
    sizes = [
        {"alphabet": "sdm12", "human": "4", "swissprot": "5"},
        {"alphabet": "protein20", "human": "4", "swissprot": "4"},
    ]
    assert plot_formula_vs_fitted.pairs(sizes) == {"protein20": [4], "sdm12": [4, 5]}


def test_masks_icon_keeps_its_size_and_is_upright():
    box = plot_formula_vs_fitted.icon(plot_formula_vs_fitted.MASKS_ICON).get_extents()
    assert (box.x0, box.x1) == pytest.approx((-10, 10))  # x runs from 2 to 22 of 24
    assert (box.y0, box.y1) == pytest.approx((-6, 6))  # y runs from 6 to 18 of 24


def test_alphabets_are_shown_in_one_order():
    sizes = HERE.parents[1] / "docs/evalue_check/nullomer_ksizes.tsv"
    listed = [line.split("\t")[0] for line in sizes.read_text().splitlines()[1:]]
    assert len(listed) == 24
    assert list(alphabet_order.ORDER) == listed
    heights, headings, end = alphabet_order.layout({"cys2": 1, "gbmr4": 2, "protein20": 1})
    assert heights == {"protein20": [1], "gbmr4": [3.3, 4.3], "cys2": [6.6]}
    assert [name for _, name in headings] == ["20 letters", "4\u20138 letters", "control"]
    assert end == pytest.approx(7.9)


def test_ksizes_of_one_alphabet_sit_together():
    rows = alphabet_order.layout({"protein20": 1, "gbmr4": 2, "polarity4": 2})
    heights, headings, end = plot_per_ksize.spaced(*rows, gap=0.5)
    assert heights == {"protein20": [1], "gbmr4": [3.8, 4.8], "polarity4": [6.3, 7.3]}
    assert headings == [(0, "20 letters"), (2.8, "4\u20138 letters")]
    assert end == pytest.approx(rows[2] + 1.5)


def test_an_alphabet_that_is_not_listed_is_an_error():
    with pytest.raises(ValueError, match="hp_new2"):
        alphabet_order.layout({"hp_new2": 1})


def test_ranked_table_follows_the_alphabet_order_then_ksize(tmp_path):
    tables = []
    for ksize, alphabets in (("20", ["hp_lehninger2"]), ("5", ["dayhoff6", "wass14"]), ("4", ["wass14"])):
        path = tmp_path / f"k{ksize}.tsv"
        rows = [f"{a}.region-scaled.fitted.plain\tpooled\t1\t0.1\n" for a in alphabets]
        path.write_text("setting\tgroup\treading\tstandard_error\n" + "".join(rows))
        tables.append(f"{ksize}={path}")
    chosen = tmp_path / "chosen.tsv"
    choose_per_ksize.main(tmp_path / "scores.tsv", chosen, *tables)
    rows = [line.split("\t")[:2] for line in chosen.read_text().splitlines()[1:]]
    assert rows == [["4", "wass14"], ["5", "wass14"], ["5", "dayhoff6"], ["20", "hp_lehninger2"]]


def test_group_job_runs_only_the_missing_runs(tmp_path):
    """Plain and masked are checked one by one, and only a half-made folder is named."""
    last = "ecoli.sub8.random.on.ecoli.random_db.hits.csv.gz"
    here = Path(__file__).resolve().parent
    for folder in ("logs", "shared/scripts"):
        (tmp_path / folder).mkdir(parents=True)
    (tmp_path / "logs/run_combined.sbatch").write_text((here / "run_combined.sbatch").read_text())
    stand_in = f'mkdir "$OUT" && echo "${{OUT##*.}}" >> "{tmp_path}/ran" && gzip < /dev/null > "$OUT/{last}"\n'
    (tmp_path / "shared/scripts/run_checks.sbatch").write_text(stand_in)
    (tmp_path / "list").write_text("sdm12 4 region-scaled closed-form\n")
    (tmp_path / "groups").write_text("sdm12\n")

    def submit(runs, **masks):
        env = {"PATH": os.environ["PATH"], "ROOT": tmp_path, "RUNS": runs, "LIST": tmp_path / "list",
               "GROUPS_FILE": tmp_path / "groups", "SLURM_ARRAY_TASK_ID": "1", **masks}  # fmt: skip
        (tmp_path / "ran").write_text("")
        job = subprocess.run(["bash", here / "run_combined_group.sbatch"], env=env, capture_output=True, text=True)
        return job.returncode, (tmp_path / "ran").read_text().split(), job.stdout

    assert submit("a", MASKS="masked") == (0, ["masked"], "")
    assert submit("a", MASKS="plain") == (0, ["plain"], "")
    assert submit("a") == (0, [], "")
    assert submit("b", MASKS="plain") == (0, ["plain"], "")
    assert submit("b") == (0, ["masked"], "")
    assert submit("c") == (0, ["plain", "masked"], "")
    half_made = tmp_path / "c/ecoli/sdm12.region-scaled.closed-form.masked"
    (half_made / last).unlink()
    code, ran, printed = submit("c")
    assert (code, ran) == (1, [])
    assert f"{half_made};" in printed and ".plain" not in printed
