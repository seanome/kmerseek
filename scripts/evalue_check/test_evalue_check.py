"""Known answers for the scripts that count chance pairs. Sequences are cut from the
ribonuclease test proteins of tests/testdata/fasta."""

import gzip
import math
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))

import closed_form_control as cfc  # noqa: E402
import found_over_expected as foe  # noqa: E402
import alphabet_order  # noqa: E402
import make_alphabet_tables as mat  # noqa: E402
import make_correction_tables as mct  # noqa: E402
import make_queries as mq  # noqa: E402
import make_tables as mt  # noqa: E402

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
    assert [len(sets[e]) for e in sets] == [125, 16, 16, 16, 16, 125, 375]
    assert sets[".sub8"][1] == proteins[8]
    for ending in (".sub8.shuffled", ".sub8.random", ".sub8.reversed"):
        assert [(h, len(s)) for h, s in sets[ending]] == [
            (h, len(s)) for h, s in sets[".sub8"]
        ]
    for (_, real), (_, made) in zip(sets[".sub8"], sets[".sub8.shuffled"]):
        assert Counter(made) == Counter(real) and made != real
    assert sets[".sub8.reversed"][0][1] == proteins[0][1][::-1]


def test_random_sets_share_no_sequence(proteins):
    """Two sets drawn from one seed would share long stretches, and hits would not be chance."""
    sets = mq.query_sets(proteins)

    def words(records, k=12):  # 2e-6 shared by chance per pair of sets
        return {s[i : i + k] for _, s in records for i in range(len(s) - k + 1)}

    copies = [sets[".random_x3"][i : i + 125] for i in (0, 125, 250)]
    made = [words(r) for r in (sets[".random_db"], sets[".sub8.random"], *copies)]
    assert all(not a & b for i, a in enumerate(made) for b in made[:i])
    assert len({name for name, _ in sets[".random_x3"]}) == 375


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


def test_reads_the_compressed_hits_run_checks_keeps(proteins, tmp_path):
    fasta, hits = tmp_path / "q.fasta", tmp_path / "hits.csv.gz"
    mq.write_fasta(fasta, proteins[:4])
    header = "query_name,target_name,region_evalue,region_evalue_source,region_ka_evalue"
    row = f'"{proteins[0][0]}","{proteins[20][0]}",0.95,ka_step,1.2'
    hits.write_bytes(gzip.compress(f"{header}\n{row}\n".encode()))
    # The plain E-value is 1.2, so the pair counts at E <= 1 only with the correction.
    for option, pairs in (([], 1), (["--uncorrected"], 0)):
        out = subprocess.run(
            [sys.executable, HERE / "found_over_expected.py", "--hits", hits, "--queries", fasta,
             *option],
            capture_output=True, text=True, check=True,
        ).stdout  # fmt: skip
        assert f"all\t1.0\tpooled\t4\t{pairs}\t4.0000\t{pairs / 4:.4f}" in out.splitlines()


def test_closed_form_control_counts_pairs_by_their_best_raw_score():
    """At k = 5 the count starts at score 6. A query of 100 residues against one of 60 targets of
    16 with K 0.5 and lambda ln 2 has 0.5 x 100 x 16 / 2^6 = 12.5 regions of score 6 or more, and
    3.125 of score 8, so all but e^-12.5 and e^-3.125 of the pairs should have one."""
    region = dict(region_n_mismatches="0")
    # 8 positions with one mismatch score 7 - 2 = 5, below the pair's own exact run of 6.
    weak = dict(query_name="q", target_name="t0", region_length="8", region_n_mismatches="1")
    hits = [weak] + [
        dict(region, query_name="q", target_name=f"t{i}", region_length=str(6 + (i % 3)))
        for i in range(60)
    ]
    best = cfc.best_scores(hits)
    assert best["q", "t0"] == 6 and len(best) == 60
    table = cfc.control(best.values(), [100], [16] * 60, 0.5, math.log(2), 5)
    assert [(s, pairs) for s, pairs, *_ in table] == [(6, 60), (7, 40), (8, 20)]
    assert table[0][2] == pytest.approx(60 * (1 - math.exp(-12.5)))
    assert table[2][3] == pytest.approx(20 / (60 * (1 - math.exp(-3.125))))
    with pytest.raises(ValueError, match="fewer than 30 pairs"):
        cfc.control([6] * 29, [100], [16] * 60, 0.5, math.log(2), 5)


def test_control_passes_within_a_quarter_either_way():
    assert mat.passes([0.8, 1.0, 1.25])
    assert not mat.passes([0.79, 1.0, 1.0])
    assert not mat.passes([1.0, 1.0, 1.26])


def test_ksize_from_the_name_or_the_table():
    assert mt.ksize_of("hp_lehninger2_k19") == 19
    assert mt.ksize_of("hp_lehninger2") == 29
    assert mt.ksize_of("protein20") == 6


def test_make_tables_stops_on_a_missing_before_folder(tmp_path):
    done = subprocess.run(
        [sys.executable, HERE / "make_tables.py", "--root", tmp_path, "--before",
         tmp_path / "missing", "--chosen", "protein20=closed-form", "--out", tmp_path / "out"],
        capture_output=True, text=True, check=False,
    )  # fmt: skip
    assert done.returncode == 2 and "is not a folder" in done.stderr


def test_too_few_pairs_has_its_own_exit_status():
    with pytest.raises(cfc.TooFewPairs):
        cfc.control([9], [100], [1000], 0.9, 2.8, 5)
    assert cfc.TOO_FEW_PAIRS == 3


def test_expected_pairs_add_up_over_lengths():
    """Two queries (10, 20) and targets (5, 5, 30) at 0.01 regions per residue pair."""
    products = [50, 50, 300, 100, 100, 600]
    by_hand = sum(1 - math.exp(-0.01 * p) for p in products)
    assert cfc.expected_pairs([10, 20], [5, 5, 30], 0.01) == pytest.approx(by_hand)
    # With rare regions the pairs are the regions: 1e-9 x 30 x 40.
    assert cfc.expected_pairs([10, 20], [5, 5, 30], 1e-9) == pytest.approx(1.2e-6)


def test_scored_with_says_when_no_line_was_fitted(tmp_path):
    (tmp_path / "ecoli.fit.csv").touch()
    real, random = "yeast.sub8.on.ecoli.classes.tsv", "ecoli.sub8.random.on.ecoli.random_db.tsv"
    assert mt.scored_with(tmp_path, "fitted", real) == "line"
    assert mt.scored_with(tmp_path, "fitted", random) == "exact runs, no line"
    assert mt.scored_with(tmp_path, "closed-form", random) == "closed form"


def test_make_alphabet_tables_refuses_a_folder_without_controls(tmp_path):
    listing = tmp_path / "alphabets.tsv"
    listing.touch()
    done = subprocess.run(
        [sys.executable, HERE / "make_alphabet_tables.py", "--auto", listing, "--default", listing,
         "--control", tmp_path, "--out", tmp_path],
        capture_output=True, text=True, check=False,
    )  # fmt: skip
    assert done.returncode == 2 and "holds no *.control.tsv" in done.stderr
    assert not (tmp_path / "table3_control.tsv").exists()


def test_uncorrected_reads_the_plain_evalue_of_a_ka_step_row_only():
    row = dict(query_name="q", target_name="t", region_evalue="0.95", region_ka_evalue="1.2")
    for source, evalue in (("ka_step", 1.2), ("ka", 0.95), ("run_step", 0.95)):
        rows = [dict(row, region_evalue_source=source)]
        assert foe.lowest_evalues(rows, uncorrected=True) == {("q", "t"): evalue}
        assert foe.lowest_evalues(rows) == {("q", "t"): 0.95}


def test_every_alphabet_has_one_place_in_the_fixed_order():
    with open(HERE / "alphabets.tsv") as f:
        known = [line.split()[0] for line in f]
    listed = alphabet_order.ORDER
    assert sorted(listed) == sorted(known) and len(listed) == 24
    mixed = ["cys2", "hp_lehninger2", "hp_lehninger2_k19", "gbmr4", "protein20", "sdm12"]
    assert sorted(mixed, key=mt.place) == [
        "protein20", "sdm12", "gbmr4", "hp_lehninger2_k19", "hp_lehninger2", "cys2"
    ]  # fmt: skip


def test_uncorrected_table_names():
    assert mct.uncorrected("a.on.ecoli.tsv") == "a.on.ecoli.uncorrected.tsv"
    assert mct.uncorrected("a.on.ecoli.classes.tsv") == "a.on.ecoli.uncorrected.classes.tsv"


def test_correction_tables_have_every_row_and_stop_on_a_missing_table(tmp_path):
    """Each table is found_over_expected.py's layout with 4 queries and a reading of 1 (0.5 without
    the factor). Table 4 has 12 protein20 runs of 4 kinds and 2 massspec18 runs of 5 + 4 kinds,
    table 5 six alphabets of 5 + 4 kinds, 15 rows each: the sizes of the committed tables."""

    def fill(folder, db, kinds=None):
        folder.mkdir(parents=True)
        for _, name, wanted in kinds or mt.KINDS[db]:
            for file, ratio in ((name, 1.0), (mct.uncorrected(name), 0.5)):
                rows = [(wanted, c, g, 4, 4, 4.0, ratio) for c in mt.CUTOFFS for g in mt.GROUPS]
                mt.write(folder / file, foe.COLUMNS, rows)

    root, scaled, k5, out = (tmp_path / d for d in ("root", "scaled", "k5", "out"))
    out.mkdir()
    for option in ("fitted", "closed-form"):
        for s in (1, 5, 10):
            for m in (1, 2):
                own = [k for k in mt.KINDS["ecoli"] if k[0] != "random on random"]
                fill(scaled / f"s{s}.{option}.m{m}", "ecoli", own)
        for db in mt.KINDS:
            fill(k5 / db / f"massspec18.{option}", db)
    for alphabet in mct.CLOSED_FORM:
        for db in mt.KINDS:
            fill(root / db / f"{alphabet}.closed-form", db)

    def run():
        return subprocess.run(
            [sys.executable, HERE / "make_correction_tables.py", "--root", root, "--scaled", scaled,
             "--k5", k5, "--out", out],
            capture_output=True, text=True, check=False,
        )  # fmt: skip

    assert run().stdout == "table 4: 990 rows; table 5: 810 rows\n"
    committed = HERE.parents[1] / "docs/validation/closed_form_k"
    for name in ("table4_scaled_and_k5.tsv", "table5_whole_number_correction.tsv"):
        made, kept = ((d / name).read_text().splitlines() for d in (out, committed))
        keys = 9 if name.startswith("table4") else 6
        assert [r.split("\t")[:keys] for r in made] == [r.split("\t")[:keys] for r in kept]
        (out / name).unlink()

    for gone in (
        scaled / "s5.fitted.m1/yeast.sub8.shuffled.on.ecoli.tsv",
        k5 / "yeast/massspec18.fitted/ecoli.sub8.random.on.yeast.random_db.tsv",
        root / "ecoli/wass14.closed-form/ecoli.sub8.random.on.ecoli.random_db.tsv",
        root / "yeast/protein20.closed-form/ecoli.sub8.on.yeast.uncorrected.classes.tsv",
    ):
        text = gone.read_text()
        gone.unlink()
        done = run()
        assert done.returncode == 1 and f"{gone} is missing" in done.stderr
        assert not list(out.iterdir())
        gone.write_text(text)
