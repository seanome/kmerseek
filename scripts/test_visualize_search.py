"""Tests for visualize_search.py.

Run with: /Users/olga/anaconda3/envs/kmerseek-dev/bin/python3 -m pytest scripts/test_visualize_search.py -v

The search fixture is CED-9 (tests/testdata/fasta/ced9.fasta) searched against the
25-protein BCL-2 family FASTA at hp_lehninger2 k=12, exact (the index was built with
--ka-queries 0, so it has no Karlin-Altschul fit), with every pair written
(--min-shared-kmers 0 --max-evalue inf): 331 rows, 25 targets, the same as the exact search in
test_cli_search_writes_no_inf (src/rust/tests/test_cli.rs). Its region_evalue values are the
"exact" rows of docs/images/evalue_cut_ced9_bcl2_25_hp_k12.tsv to 12 digits. The Pfam table
is those targets' rows from Pfam-A.regions.
"""

import os
import sys

import polars as pl
import pytest

sys.path.insert(0, os.path.dirname(__file__))
import visualize_search as vs
from visualize_hits import iter_query_rows, load_query_names, load_rows_for_queries, scan_csv

HERE = os.path.dirname(__file__)
TESTDATA = os.path.join(HERE, "testdata")
FASTA_DIR = os.path.join(HERE, "..", "tests", "testdata", "fasta")
SEARCH_CSV = os.path.join(TESTDATA, "ced9_vs_bcl2_25.hp.k12.search.csv")
CED9_FASTA = os.path.join(FASTA_DIR, "ced9.fasta")
TARGETS_FASTA = os.path.join(FASTA_DIR, "bcl2_first25_uniprotkb_accession_O43236_OR_accession_2025_02_06.fasta.gz")
DOMAIN_TABLES = [os.path.join(TESTDATA, "bcl2_25_pfam_domains.tsv"), os.path.join(TESTDATA, "bcl2_ced9_pfam_domains.tsv")]

BCL2 = "sp|P10415|BCL2_HUMAN Apoptosis regulator Bcl-2 OS=Homo sapiens OX=9606 GN=BCL2 PE=1 SV=2"
BCL2_TREMBL = "tr|A9QXG9|A9QXG9_HUMAN Apoptosis regulator Bcl-2 OS=Homo sapiens OX=9606 GN=bcl-2 PE=2 SV=1"


@pytest.fixture
def rows():
    lazy = scan_csv(SEARCH_CSV)
    ((query_name, rows),) = iter_query_rows(load_rows_for_queries(lazy, load_query_names(lazy)))
    return query_name, rows


def test_read_fasta_handles_gzip_and_plain():
    ced9 = vs.read_fasta(CED9_FASTA)
    assert list(ced9) == ["sp|P41958|CED9_CAEEL Apoptosis regulator ced-9 OS=Caenorhabditis elegans OX=6239 GN=ced-9 PE=1 SV=1"]
    assert len(next(iter(ced9.values()))) == 280
    targets = vs.read_fasta(TARGETS_FASTA)
    assert len(targets) == 25
    assert len(targets[BCL2]) == 239


def test_header_fields_and_description():
    assert vs.header_field(BCL2, "GN") == "BCL2"
    assert vs.header_field(BCL2, "OS") == "Homo sapiens"
    assert vs.header_field("gene1", "GN") is None
    assert vs.description(BCL2) == "Apoptosis regulator Bcl-2"
    assert vs.description("gene1") == ""


def test_protein_key_folds_trembl_copies_of_one_gene():
    assert vs.protein_key(BCL2) == ("bcl2", "Homo sapiens")
    assert vs.protein_key(BCL2_TREMBL) == vs.protein_key(BCL2)
    assert vs.protein_key("gene1 some description") == ("gene1 some description", None)


def test_ranking_is_each_targets_lowest_region_evalue(rows):
    _, rows = rows
    stat = vs.ranking(rows)
    assert len(stat) == 25
    # RTN3's lowest region_evalue as the fixture CSV writes it. The "exact" RTN3 row of
    # docs/images/evalue_cut_ced9_bcl2_25_hp_k12.tsv agrees to 12 digits; the last digits
    # differ between the machines the two were made on.
    rtn3 = next(t for t in stat if "RTN3_HUMAN" in t)
    assert stat[rtn3] == 0.13949448940010925
    assert min(stat.values()) == stat[rtn3]


def test_csv_check_refuses_only_a_csv_that_cannot_rank(rows):
    # kmerseek 0.4 wrote region_evalue but no region_evalue_source (added in 0.5), with inf on
    # every region it did not extend. A 0.4 search without extension has no finite E-value
    # and is refused; an extended one is ranked by its E-values, as the fixture's are.
    _, rows = rows
    old = [{k: v for k, v in r.items() if k != "region_evalue_source"} for r in rows]
    vs.require_current_csv(pl.LazyFrame(old))
    unextended = [dict(r, region_evalue="inf") for r in old]
    with pytest.raises(SystemExit, match="kmerseek 0.4 without extension"):
        vs.require_current_csv(pl.LazyFrame(unextended))
    no_column = [{k: v for k, v in r.items() if k != "region_evalue"} for r in old]
    with pytest.raises(SystemExit, match="no region of the search CSV"):
        vs.require_current_csv(pl.LazyFrame(no_column))


def test_ranking_puts_an_empty_region_evalue_last(rows):
    _, rows = rows
    with_evalue = [dict(r, region_evalue="1e-3") for r in rows]
    fbx10 = next(r["target_name"] for r in rows if "FBX10_HUMAN" in r["target_name"])
    with_evalue = [dict(r, region_evalue="") if r["target_name"] == fbx10 else r for r in with_evalue]
    stat = vs.ranking(with_evalue)
    assert stat[fbx10] == float("inf")
    assert sorted(set(stat.values())) == [1e-3, float("inf")]


def test_bits_column_only_with_extension(rows):
    """The fixture search ran without extension, so no region has bits and the page shows no
    score columns. The
    two values added here are a real extended kmerseek row: Botryllus BHF against
    PG03_MYCTO, gbmr4 k = 19, in protein-function-annotation-leaderboard's test inputs."""
    _, rows = rows
    assert vs.score_columns(rows) == []
    assert vs.region_bits(rows[0]) is None
    extended = [dict(r, region_evalue="0.00483513525031053", region_ka_bits="42.987877375018655") for r in rows]
    columns = vs.score_columns(extended)
    assert [(c["key"], c["label"], c["better"]) for c in columns] == [("stat", "E-value", "low"), ("bits", "bits", "high")]
    assert vs.region_bits(extended[0]) == 42.987877375018655
    assert vs.region_bits(dict(rows[0], region_ka_bits="0.0")) is None


def test_rank_proteins_orders_by_statistic_and_caps(rows):
    _, rows = rows
    ranked = vs.rank_proteins(rows, max_rows=100)
    assert len(ranked) == 25  # every fixture target is a different gene
    names = [t.split("|")[2].split()[0] for t, _, _ in ranked]
    # The three lowest exact region_evalue values in docs/images/evalue_cut_ced9_bcl2_25_hp_k12.tsv.
    assert names[:3] == ["RTN3_HUMAN", "BNIP2_HUMAN", "FBX10_HUMAN"]
    assert [others for _, others, _ in ranked] == [[]] * 25
    stats = [s for _, _, s in ranked]
    assert stats == sorted(stats)
    assert vs.rank_proteins(rows, max_rows=5)[4][0] == ranked[4][0]


def test_rank_proteins_ignores_csv_row_order(rows):
    _, rows = rows
    ranked = vs.rank_proteins(rows, max_rows=100)
    assert vs.rank_proteins(rows[::-1], max_rows=100) == ranked


def test_coverage_counts_entries_per_query_residue(rows):
    _, rows = rows
    cov = vs.coverage(rows, query_length=280, ksize=12, solid_identical=5)
    assert len(cov["any"]) == 280 and len(cov["solid"]) == 280
    # 13 targets have a region longer than k = 12 over CED-9 residue 174: B2CL1, B2CL2,
    # B2L13, BAK, BBC3, BCL2, BNIP2, BOK, FBX10, FKBP8, MCL1, RTN3 and XIAP (counted from the
    # fixture CSV's region_start, region_end and region_length).
    assert max(cov["any"]) == 13
    assert cov["any"].index(max(cov["any"])) == 173  # 0-based: residue 174, inside BH1
    assert max(cov["solid"]) == 3
    assert all(s <= a for s, a in zip(cov["solid"], cov["any"]))
    assert cov["any"][:3] == [2, 3, 5]


def test_has_pair_rejects_a_binary_without_the_subcommand(tmp_path):
    fake = tmp_path / "kmerseek"
    fake.write_text("#!/bin/sh\nexit 1\n")
    fake.chmod(0o755)
    assert not vs.has_pair(str(fake))
    assert not vs.has_pair(str(tmp_path / "missing"))


def _kmerseek():
    try:
        return vs.find_kmerseek(None)
    except SystemExit:
        return None


@pytest.mark.skipif(_kmerseek() is None, reason="needs a kmerseek build with `pair`")
def test_report_end_to_end(rows, tmp_path):
    query_name, rows = rows
    args = vs._build_arg_parser().parse_args([
        "--csv", SEARCH_CSV, "--query-fasta", CED9_FASTA, "--target-fasta", TARGETS_FASTA,
        "--output-dir", str(tmp_path), "--domains", *DOMAIN_TABLES, "--max-rows", "12",
    ])
    report = vs.SearchReport(args, _kmerseek(), vs.load_domains(args.domains)).report(query_name, rows)
    assert report["query"]["label"] == "CED9_CAEEL"
    assert report["query"]["domains"] == [{"name": "BH4", "start": 76, "end": 101}, {"name": "Bcl-2", "start": 116, "end": 221}]
    assert report["stat_name"] == "E-value"
    assert report["score_columns"] == []  # the fixture search ran without extension
    assert (report["n_entries"], report["n_proteins"], len(report["rows"])) == (25, 25, 12)
    bcl2 = next(r for r in report["rows"] if r["label"] == "BCL2_HUMAN")
    assert (bcl2["length"], bcl2["n_runs"], bcl2["best_length"], bcl2["best_identical"], bcl2["n_shared"]) == (239, 6, 19, 5, 24)
    assert bcl2["bits"] is None
    assert bcl2["runs"][0] == {"number": 1, "query_start": 162, "query_end": 181, "target_start": 138, "target_end": 157, "length": 19, "identical": 5, "polar": 5}
    html = vs.render_report(report)
    assert "<title>CED9_CAEEL kmerseek hits</title>" in html
    assert "__TITLE__" not in html and "__DATA__" not in html
    assert html.count("</script>") == 2
    assert 'R = {"query": {"label": "CED9_CAEEL"' in html


def test_evalue_note_names_the_whole_score_factor_only_where_it_is_used():
    factor = "(1 - e^-lambda) / lambda"
    assert factor in vs.evalue_note([{"region_evalue_source": "ka_step"}])
    assert factor not in vs.evalue_note([{"region_evalue_source": "ka"}])
