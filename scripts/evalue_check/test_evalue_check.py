"""Known answers for the scripts that count chance pairs. Sequences are cut from the
ribonuclease test proteins of tests/testdata/fasta."""

import csv
import gzip
import math
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))

import area_tables as at  # noqa: E402
import closed_form_control as cfc  # noqa: E402
import cut_pieces as cp  # noqa: E402
import found_over_expected as foe  # noqa: E402
import make_queries as mq  # noqa: E402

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


def test_pieces_are_the_long_queries_cut(proteins):
    """Two of the 125 ribonucleases, one long and one short; only the long one is cut."""
    long = next(p for p in proteins if len(p[1]) >= 500)
    short = next(p for p in proteins if len(p[1]) < 500)
    sources = [long, short]
    files = cp.query_files(mq.reverse(sources), sources)
    assert [h for h, _ in files["whole.fasta"]] == [long[0]]
    cut, full = files["pieces.fasta"], len(long[1]) // 100
    assert [len(s) for _, s in cut] == [100] * full
    assert "".join(s for _, s in cut) == long[1][::-1][: 100 * full]
    assert len({h for h, _ in cut}) == full
    assert files["pieces.source.fasta"] == [(h, long[1]) for h, _ in cut]


def test_closer_to_one():
    assert at.closer("0.42", "0.90") == "yes"
    assert at.closer("0.90", "1.20") == "no"
    assert at.closer("0.90", "0.90") == "same"
    # 0.90 and 1.10 are equally far from 1, whatever the last bit of the subtraction says.
    assert at.closer("0.9000", "1.1000") == "same"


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


def test_closed_form_control_counts_pairs_by_their_best_raw_score():
    """At k = 5 the count starts at score 6. One query of 100 residues against 1,000 with
    K 0.5 and lambda ln 2 promises 0.5 x 100 x 1000 / 2^6 = 781.25 regions of score 6 or more."""
    region = dict(region_n_mismatches="0")
    # 8 positions with one mismatch score 7 - 2 = 5, below the pair's own exact run of 6.
    weak = dict(query_name="q", target_name="t0", region_length="8", region_n_mismatches="1")
    hits = [weak] + [
        dict(region, query_name="q", target_name=f"t{i}", region_length=str(6 + (i % 3)))
        for i in range(60)
    ]
    best = cfc.best_scores(hits)
    assert best["q", "t0"] == 6 and len(best) == 60
    table = cfc.control(best.values(), [100], 0.5, math.log(2), 1000, 5)
    assert [(s, pairs) for s, pairs, *_ in table] == [(6, 60), (7, 40), (8, 20)]
    assert table[0][2] == pytest.approx(781.25)
    assert table[2][3] == pytest.approx(20 / 195.3125)
    with pytest.raises(ValueError, match="fewer than 30 pairs"):
        cfc.control([6] * 29, [100], 0.5, math.log(2), 1000, 5)


def test_choose_takes_the_count_nearer_1_that_lifts_no_group_above_the_limit():
    # Neither above 1.25: the nearer one.
    assert at.choose(["0.5", "0.9"], ["0.9", "0.95"]) == ("score-length", 2, 0, 0)
    assert at.choose(["0.9", "0.9"], ["0.5", "0.5"]) == ("residues", 0, 2, 0)
    # One above 1.25: the other, though it is further from 1.
    assert at.choose(["0.3", "0.9"], ["1.26", "1"]) == ("residues", 2, 0, 1)
    assert at.choose(["1.3", "0.9"], ["0.6", "0.8"]) == ("score-length", 0, 2, 0)
    # Both above 1.25: never lift another group above it.
    assert at.choose(["1.5", "0.1", "0.5"], ["1.4", "1.3", "1"]) == ("residues", 3, 0, 1)
    assert at.choose(["1.5", "0.1", "0.5"], ["1.4", "1.25", "1"]) == ("score-length", 3, 0, 0)


def test_choice_csv_follows_from_options_csv():
    tables = Path(__file__).resolve().parents[2] / "docs" / "ka_area"
    options, expected = (
        list(csv.DictReader((tables / name).open(newline="")))
        for name in ("options.csv", "choice.csv")
    )
    assert len(expected) == 8
    for want in expected:
        rows = [r for r in options if r["alphabet"] == want["alphabet"]]
        assert [str(x) for x in at.choice_row(rows)] == list(want.values())
        assert want["rule_picks"] == want["default"]
