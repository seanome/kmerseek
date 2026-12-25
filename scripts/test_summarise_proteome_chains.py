"""The two tables of summarise_proteome_chains.py on counts small enough to check by hand."""

import polars as pl

import summarise_proteome_chains as summarise

LENGTHS = ["1-200", "201-400", "401-800", "801+"]
# At E <= 10, pairs for each target length without chaining and for each build with it.
PAIRS = {
    ("ecoli_shuffled", "nochain", "old"): [4, 5, 6, 7],
    ("ecoli_shuffled", "nochain", "new"): [4, 5, 6, 7],
    ("ecoli_shuffled", "chain30", "old"): [4, 5, 6, 7],
    ("ecoli_shuffled", "chain30", "new"): [4, 5, 6, 8],
    ("ecoli_shuffled", "chain100", "old"): [8, 6, 6, 7],
    ("ecoli_shuffled", "chain100", "new"): [5, 6, 7, 9],
    ("yeast_shuffled", "nochain", "old"): [1, 5, 9, 13],
    ("yeast_shuffled", "nochain", "new"): [1, 5, 9, 13],
    ("yeast_shuffled", "chain30", "old"): [1, 5, 9, 13],
    ("yeast_shuffled", "chain30", "new"): [1, 5, 9, 13],
    ("yeast_shuffled", "chain100", "old"): [3, 6, 11, 13],
    ("yeast_shuffled", "chain100", "new"): [1, 6, 10, 15],
}
# Every other search with shuffled queries has one pair for each target length, but for these.
OTHER_PAIRS = {
    ("protein20", 10.0, "ecoli_shuffled", "chain100", "old"): [3, 1, 2, 1],
    ("protein20", 10.0, "ecoli_shuffled", "chain100", "new"): [2, 1, 1, 3],
    ("gbmr4", 1.0, "yeast_shuffled", "chain100", "old"): [1, 1, 1, 3],
}
EXPECTED = {
    "ecoli_shuffled": [2.0, 4.0, 6.0, 8.0],
    "yeast_shuffled": [4.0, 6.0, 4.0, 6.0],
}


def write_counts(path):
    """Two alphabets: gbmr4 with PAIRS, protein20 with OTHER_PAIRS. The rows at
    E <= 0.001 and the real queries, with no expected number, must not be counted."""
    rows = []
    for alphabet in ("protein20", "gbmr4"):
        for (query, mode, build), pairs in PAIRS.items():
            for cutoff, scale in ((10.0, 1.0), (1.0, 0.1), (0.001, 0.0001)):
                for i, length in enumerate(LENGTHS):
                    setting = (alphabet, cutoff, query, mode, build)
                    n = OTHER_PAIRS.get(setting, [1] * 4)[i]
                    if alphabet == "gbmr4" and cutoff == 10.0:
                        n = pairs[i]
                    if cutoff == 0.001:
                        n = 1000
                    expected = EXPECTED[query][i] * scale
                    rows.append(
                        (alphabet, query, mode, build, length, n, cutoff, expected)
                    )
            rows.append((alphabet, "ecoli", mode, build, "1-200", 1000, 10.0, None))
    columns = [
        "alphabet",
        "query",
        "mode",
        "build",
        "target_length",
        "pairs",
        "cutoff",
        "expected",
    ]
    pl.DataFrame(
        rows, schema=columns, orient="row", infer_schema_length=None
    ).write_csv(path, separator="\t")


def values(table, column):
    """A column of numbers, without the last digits that division leaves."""
    return table[column].round(9).to_list()


def test_tables_of_hand_made_counts(tmp_path, capsys):
    write_counts(tmp_path / "counts.tsv")
    summarise.main(tmp_path)

    def rows(name, alphabet, cutoff, mode):
        return pl.read_csv(tmp_path / name, separator="\t").filter(
            alphabet=alphabet, cutoff=cutoff, mode=mode
        )

    table1 = rows("table1_total_pairs.tsv", "gbmr4", 10.0, "chain100")
    assert table1["target_length"].to_list() == LENGTHS
    assert values(table1, "expected") == [6.0, 10.0, 10.0, 14.0]
    assert table1["pairs_nochain"].to_list() == [5, 10, 15, 20]
    assert table1["pairs_old"].to_list() == [11, 12, 17, 20]
    assert table1["pairs_new"].to_list() == [6, 12, 17, 24]
    assert values(table1, "old_over_expected") == [1.833333333, 1.2, 1.7, 1.428571429]
    assert values(table1, "new_over_expected") == [1.0, 1.2, 1.7, 1.714285714]
    assert table1["new_is_closer"].to_list() == ["yes", "same", "same", "no"]

    table2 = rows("table2_added_pairs.tsv", "gbmr4", 10.0, "chain100")
    assert table2["target_length"].to_list() == LENGTHS
    assert values(table2, "expected_share") == [0.15, 0.25, 0.25, 0.35]
    assert table2["added_old"].to_list() == [6, 2, 2, 0]
    assert table2["added_new"].to_list() == [1, 2, 2, 4]
    assert values(table2, "added_old_share") == [0.6, 0.2, 0.2, 0.0]
    assert values(table2, "added_new_share") == [
        0.111111111,
        0.222222222,
        0.222222222,
        0.444444444,
    ]
    assert values(table2, "added_old_if_by_share") == [1.5, 2.5, 2.5, 3.5]
    assert values(table2, "added_new_if_by_share") == [1.35, 2.25, 2.25, 3.15]

    # Both builds below the expected number: the one with more pairs is closer.
    below = rows("table1_total_pairs.tsv", "protein20", 10.0, "chain100")
    assert values(below, "expected") == [6.0, 10.0, 10.0, 14.0]
    assert below["pairs_old"].to_list() == [4, 2, 3, 2]
    assert below["pairs_new"].to_list() == [3, 2, 2, 4]
    assert below["new_is_closer"].to_list() == ["no", "same", "no", "yes"]

    assert values(
        rows("table1_total_pairs.tsv", "gbmr4", 1.0, "chain100"), "expected"
    ) == [
        0.6,
        1.0,
        1.0,
        1.4,
    ]
    # At E <= 1 only the old build adds pairs, all to the longest targets.
    one = rows("table2_added_pairs.tsv", "gbmr4", 1.0, "chain100")
    assert one["added_old"].to_list() == [0, 0, 0, 2]
    assert values(one, "added_old_if_by_share") == [0.3, 0.5, 0.5, 0.7]

    # "all" adds the two alphabets.
    both = rows("table1_total_pairs.tsv", "all", 10.0, "chain100")
    assert values(both, "expected") == [12.0, 20.0, 20.0, 28.0]
    assert both["pairs_nochain"].to_list() == [7, 12, 17, 22]
    assert both["pairs_new"].to_list() == [9, 14, 19, 28]
    low = rows("table1_total_pairs.tsv", "all", 1.0, "chain30")
    assert low["pairs_old"].to_list() == [4, 4, 4, 4]

    # The old build adds nothing at chain30, so its shares are empty.
    none = rows("table2_added_pairs.tsv", "gbmr4", 10.0, "chain30")
    assert values(none, "added_old_share") == [None] * 4
    assert values(none, "added_new_share") == [0.0, 0.0, 0.0, 1.0]

    # 4.5^2/1.5 + 0.5^2/2.5 + 0.5^2/2.5 + 3.5 = 17.2 for the old build at chain100;
    # 0.35^2/1.35 + 2 x 0.25^2/2.25 + 0.85^2/3.15 = 0.3757 for the new one.
    # 0.15 + 0.25 + 0.25 + 0.65^2/0.35 = 1.8571 for the new one at chain30.
    printed = capsys.readouterr().out.splitlines()
    assert "gbmr4\t10.0\tchain100\t17.2000\t0.3757" in printed
    assert "gbmr4\t10.0\tchain30\tnot defined\t1.8571" in printed
    assert printed[0] == "alphabet\tcutoff\tmode\tdistance_old\tdistance_new"
    assert [line.split("\t")[:3] for line in printed[1:]] == [
        [alphabet, cutoff, mode]
        for alphabet in ("gbmr4", "protein20", "all")
        for cutoff in ("10.0", "1.0")
        for mode in ("chain30", "chain100")
    ]
    for name in ("table1_total_pairs.tsv", "table2_added_pairs.tsv"):
        table = pl.read_csv(tmp_path / name, separator="\t")
        assert table.select("alphabet", "cutoff", "mode", "target_length").rows() == [
            (alphabet, cutoff, mode, length)
            for alphabet in ("gbmr4", "protein20", "all")
            for cutoff in (10.0, 1.0)
            for mode in ("chain30", "chain100")
            for length in LENGTHS
        ]
