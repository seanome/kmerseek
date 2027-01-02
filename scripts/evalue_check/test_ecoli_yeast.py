"""Known answers for the E. coli against yeast test. Sequences are the ribonuclease test proteins."""

import csv
import gzip
import os
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))

import ecoli_yeast  # noqa: E402
import make_queries as mq  # noqa: E402

DOCS = HERE.parents[1] / "docs/evalue_check"
FASTA = HERE.parents[1] / "tests/testdata/fasta/ribonuclease_125_entries_uniprotkb_2026_09_17.fasta.gz"
LOG = "K 0.9282, r_database 1.000 (stored in the index: closed-form lambda 2.786 at the\n"
HITS = ("query_name", "target_name", "region_evalue", "region_pr_same", "region_evalue_source")


def test_committed_settings_are_the_best_ones_at_each_alphabets_minimum_k():
    tables = [ecoli_yeast.read_tsv(DOCS / f) for f in (
        "chosen_settings_human_to_swissprot_k.tsv", "nullomer_ksizes.tsv", "ecoli_yeast_limits.tsv")]  # fmt: skip
    with open(DOCS / "ecoli_yeast_settings.tsv", newline="") as handle:
        committed = [tuple(row) for row in csv.reader(handle, delimiter="\t")]
    assert committed == list(ecoli_yeast.settings(*tables))
    minimum = {r["alphabet"]: r["human"] for r in tables[1]}
    assert [r[1] for r in committed] == [minimum[r[0]] for r in committed]
    assert {r[0]: int(r[1]) for r in committed if r[0].startswith("hp_")} == {
        "hp_kyte_doolittle2": 18, "hp_lehninger2": 19, "hp_lehninger_c_nonpolar2": 20,
        "hp_pbotc_1st_ed2": 19, "hp_thomas_dill2": 18, "hp_thomas_dill_no_c2": 18}  # fmt: skip


@pytest.mark.parametrize("above, ok", [(0, True), (1, True), (2, False)])
def test_one_of_thirty_readings_may_be_above_the_limit(above, ok):
    assert ecoli_yeast.verdict([1.26] * above + [1.25] * (30 - above)) == (30, above, ok)


def test_related_pairs_are_counted_until_one_unrelated_pair_per_query():
    pairs = [(0.1, True), (0.2, False), (0.3, True), (0.4, True), (0.4, False), (0.5, True)]
    assert ecoli_yeast.related_found(pairs, 2) == (2, False)  # the tie at 0.4 counts against
    assert ecoli_yeast.related_found(pairs, 3) == (4, True)


@pytest.fixture
def root(tmp_path):
    """A folder like the one on Sherlock, with two small 'proteomes' and one finished setting."""
    shared, source = tmp_path / "shared", tmp_path / "all.fasta"
    source.write_bytes(gzip.decompress(FASTA.read_bytes()))
    proteins = mq.read_fasta(source)
    for folder in ("queries", "uniprot", "bin", "scripts"):
        (shared / folder).mkdir(parents=True)
    species = {"ecoli": proteins[:64], "yeast": proteins[64:]}
    for name, proteome in species.items():
        for ending, records in mq.query_sets(proteome).items():
            mq.write_fasta(shared / "queries" / f"{name}{ending}.fasta", records)
        # Proteins 0 and 8 of both species share a family; no other pair does.
        lines = ["Entry\tPfam\tInterPro\tPANTHER\teggNOG\tOrthoDB\tTransmembrane"]
        for i, (header, _) in enumerate(proteome):
            lines.append(f"{header.split('|')[1]}\t{'PF00074;' if i in (0, 8) else ''}\t\t\t\t\t")
        (shared / "uniprot" / f"{name}.labels.tsv").write_text("\n".join(lines) + "\n")
    done = tmp_path / "ecoli_yeast_min_k/ecoli_yeast/protein20.region-length-scaled.closed-form.plain"
    done.mkdir(parents=True)
    (done / "settings.txt").write_text("ALPHABET=protein20\nKSIZE=4\n")
    searches = [*ecoli_yeast.CHANCE.values(), ("yeast.sub8", "ecoli"), ("ecoli.sub8", "yeast")]
    for queries, database in searches:
        q = mq.read_fasta(shared / "queries" / f"{queries}.fasta")
        t = mq.read_fasta(shared / "queries" / f"{database}.fasta")
        rows = [(q[0][0], t[0][0], 1e-5), (q[0][0], t[0][0], 3.0), (q[2][0], t[3][0], 0.5),
                (q[3][0], t[5][0], 2.0)] if queries.endswith("sub8") else [(q[2][0], t[3][0], 0.5)]  # fmt: skip
        with gzip.open(done / f"{queries}.on.{database}.hits.csv.gz", "wt", newline="") as handle:
            out = csv.writer(handle)
            out.writerow(HITS)
            out.writerows((*row, 0.0542, "ka") for row in rows)
        (done / f"{queries}.on.{database}.log").write_text(LOG)
    tools = tmp_path / "ecoli_yeast_min_k/other_tools"
    tools.mkdir()
    for tool in ("mmseqs2", "diamond"):
        for pair in ("yeast.on.ecoli", "ecoli.on.yeast"):
            (tools / f"{tool}.{pair}.tsv").write_text("0\t0\t0\n1\t8\t1e-9\n2\t3\t0.5\n")
    return tmp_path


def score(root, out):
    runs = root / "ecoli_yeast_min_k"
    return subprocess.run(
        [sys.executable, HERE / "ecoli_yeast.py", "score", runs / "ecoli_yeast", root / "shared",
         runs / "other_tools", out], capture_output=True, text=True, check=True)  # fmt: skip


def test_score_counts_related_and_unrelated_pairs(root, tmp_path):
    out = tmp_path / "scores"
    score(root, out)
    real = ecoli_yeast.read_tsv(out / "real_proteins.tsv")
    assert [(r["setting"].split(".")[0], r["queries"]) for r in real] == [
        (s, q) for s in ("protein20", "mmseqs2", "diamond") for q in ("yeast", "ecoli")]  # fmt: skip
    for row in real:
        # Queries 0 and 1 are proteins 0 and 8, each related to targets 0 and 8: four pairs.
        assert row["related_pairs"] == "4"
        assert row["unrelated_at_1"] == "1" and row["list_ended_first"] == "yes"
    assert [r["related_at_1"] for r in real] == ["1", "1", "2", "2", "2", "2"]
    assert [r["share_found"] for r in real[:3]] == ["0.25000", "0.25000", "0.50000"]
    verdict = ecoli_yeast.read_tsv(out / "verdict.tsv")
    assert [(r["ksize"], r["readings"]) for r in verdict] == [("4", "30")]


def test_a_search_still_being_written_is_left_out(root, tmp_path):
    hits = next((root / "ecoli_yeast_min_k/ecoli_yeast").glob("*/ecoli.sub8.on.yeast.hits.csv.gz"))
    hits.write_bytes(hits.read_bytes()[:-9])
    done = score(root, tmp_path / "scores")
    assert "left out, not finished, no complete ecoli.sub8.on.yeast: protein20" in done.stderr
    assert done.stdout.startswith("0 settings scored")


def launch(root, **more):
    return subprocess.run(["bash", HERE / "submit_ecoli_yeast.sh"], capture_output=True, text=True,
                          env={**os.environ, "ROOT": str(root), "DRY": "1", **more})  # fmt: skip


def test_launcher_submits_what_is_missing_and_stops_on_another_binary(root):
    shared = root / "shared"
    for f in ("run_checks.sbatch", "found_over_expected.py", "make_queries.py"):
        (shared / "scripts" / f).write_bytes((HERE / f).read_bytes())
    commit = shared / "bin/kmerseek.combined2.commit"
    commit.write_text("70d4774a115f57844ae7c01206bcd7bc2e0aa4d2\n")
    done = launch(root)
    assert done.returncode == 0, done.stderr
    assert "exists, skipped" in done.stdout and "protein20" in done.stdout
    jobs = [line for line in done.stderr.splitlines() if line.startswith("sbatch ")]
    assert len(jobs) == 17 + 2  # 18 settings, protein20 done; other tools; score
    assert any("--array=14 --mem=12G --time=690 --job-name=ecoli-yeast-hp_lehninger2-k19" in j for j in jobs)
    commit.write_text("0000000\n")
    assert launch(root).returncode == 1
