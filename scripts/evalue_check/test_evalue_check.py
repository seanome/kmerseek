"""Known answers for the scripts that count chance pairs. Sequences are cut from the
ribonuclease test proteins of tests/testdata/fasta."""

import csv
import gzip
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))

import area_tables as at  # noqa: E402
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


def run_folders(root, ka_area):
    """Folders as run_checks.sbatch leaves them, for one alphabet on E. coli and the random
    database, with every reading 1 and the score-length fits labelled `ka_area`."""
    for area in at.AREAS:
        for database in ("ecoli", "ecoli.random_db"):
            d = root / f"protein20.{area}.{database}"
            d.mkdir()
            (d / "settings.txt").write_text("ALPHABET=protein20\nKSIZE=5\n")
            label = area if area == "residues" else ka_area
            (d / f"{database}.fit.csv").write_text(
                "x,n_regions_at_least,k,r_database,bin_width,ka_area,mean_region_length,"
                f"mean_region_length_from\n1.0,30,0.1,0.9,0.5,{label},5.0,own\n"
            )
            for _, file, kind in at.KINDS["ecoli"]:
                rows = [
                    f"{kind}\t{cutoff}\t{group}\t4\t4\t4\t1.0000\n"
                    for cutoff in ("10.0", "1.0", "0.1")
                    for group in foe.GROUPS
                ]
                header = "class\tcutoff\tgroup\tqueries\tpairs\texpected\tfound_over_expected\n"
                (d / file).write_text(header + "".join(rows))
    return root


def make_area_tables(root, out):
    command = [sys.executable, HERE / "area_tables.py", "--residues", root, "--score-length", root]
    command += ["--out", out, "--alphabets", "protein20", "--chosen", "score-length"]
    return subprocess.run([*command, "--databases", "ecoli"], capture_output=True, text=True)


def test_area_tables_writes_nothing_when_a_run_does_not_fit(tmp_path):
    for name, ka_area in (("good", "score-length"), ("fell_back", "residues"), ("k", "score-length")):
        (tmp_path / name).mkdir()
        run_folders(tmp_path / name, ka_area)
    other_k = tmp_path / "k" / "protein20.score-length.ecoli" / "settings.txt"
    other_k.write_text("ALPHABET=protein20\nKSIZE=6\n")

    good = make_area_tables(tmp_path / "good", tmp_path / "good_out")
    assert (good.returncode, good.stderr) == (0, "")
    names = sorted(p.name for p in (tmp_path / "good_out").iterdir())
    assert names == ["choice.csv", "fits.csv", "options.csv", "region_lengths.csv"]
    for name, message in (
        ("fell_back", "protein20 on ecoli is not a score-length fit"),
        ("k", "protein20: runs at different k: KSIZE=5, KSIZE=6"),
    ):
        run = make_area_tables(tmp_path / name, tmp_path / f"{name}_out")
        assert (run.returncode, run.stderr.strip()) == (1, message)
        assert not (tmp_path / f"{name}_out").exists()


def test_alphabets_are_in_one_order():
    names = [a for group in at.ALPHABET_GROUPS for a in group]
    source = (HERE.parents[1] / "src/rust/alphabets.rs").read_text()
    assert len(set(names)) == len(names) == 24
    assert [a for a in names if f'"{a}"' not in source] == []
    given = ["hp_thomas_dill2", "hp_lehninger2.k23", "gbmr4", "hp_lehninger2.k19", "protein20"]
    assert sorted(given, key=at.alphabet_rank) == [
        "protein20", "gbmr4", "hp_lehninger2.k19", "hp_lehninger2.k23", "hp_thomas_dill2",
    ]  # fmt: skip
    with pytest.raises(SystemExit, match="hp_new2 is not in ALPHABET_GROUPS"):
        at.alphabet_rank("hp_new2")


@pytest.mark.parametrize("path", sorted((HERE.parents[1] / "docs/ka_area").rglob("*.csv")), ids=lambda p: "/".join(p.parts[-2:]))
def test_committed_tables_are_in_that_order(path):
    if path.name == "bcl2_places.csv":
        return  # one alphabet, not named in the table
    with open(path, newline="") as f:
        names = [row[0] for row in csv.reader(f)][1:]
    assert names and names == sorted(names, key=at.alphabet_rank)
