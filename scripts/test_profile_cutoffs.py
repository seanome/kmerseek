"""Exercise the profiling summaries without launching a search or cluster job."""

import csv
import os
from pathlib import Path
import subprocess
import sys

import pytest

SCRIPTS = Path(__file__).parent


@pytest.mark.parametrize("script", ["profile_candidate_filter", "profile_chance_minimum"])
@pytest.mark.parametrize("count,tied,expected", [(1, False, (1, 1)),
                                               (100, False, (1, 10)),
                                               (101, False, (2, 11)),
                                               (100, True, (100, 100)),
                                               (0, False, None)])
def test_profile_percentile_boundaries(tmp_path, script, count, tied, expected):
    # Run the actual summary embedded in the batch script on known ordered pairs.
    source = (SCRIPTS / f"{script}.sbatch").read_text()
    summary = source.split("<<'PY' > \"$OUT/kept.tsv\"\n", 1)[1].split("\nPY", 1)[0]
    if script == "profile_candidate_filter":
        names = [f"hp_lehninger2.k19.cap{cap}.run1" for cap in ("none", "10000", "1000", "100")]
    else:
        names = [f"protein20.k10.{cut}" for cut in ("none", "1e-6")]
        names += [f"hp_lehninger2.k19.{cut}" for cut in ("none", "1e-2", "1e-4", "1e-6", "1e-8")]
    for name in names:
        with (tmp_path / f"search_{name}.csv").open("w") as handle:
            writer = csv.writer(handle)
            writer.writerow(["query_md5", "target_md5", "region_evalue"])
            writer.writerows(("query", f"target{i}", 1 if tied else i + 1) for i in range(count))
    result = subprocess.run([sys.executable, "-c", summary, str(tmp_path)],
                            capture_output=True, text=True)
    if expected is None:
        assert result.returncode != 0
        assert "Unfiltered search contains no query-target pairs" in result.stderr
        return
    assert result.returncode == 0, result.stderr
    rows = list(csv.DictReader(result.stdout.splitlines(), delimiter="\t"))
    assert len(rows) == len(names)
    for row in rows:
        assert (int(row["top1pct_pairs"]), int(row["top10pct_pairs"])) == expected
        assert float(row["top1pct_kept_fraction"]) == 1
        assert float(row["top10pct_kept_fraction"]) == 1
        assert float(row["top1pct_max_evalue"]) == (1 if tied else expected[0])
        assert float(row["top10pct_max_evalue"]) == (1 if tied else expected[1])


@pytest.mark.parametrize("seed", ["1", "2", "3"])
def test_target_cap_breaks_complete_ties_by_name(seed):
    # A set's iteration order changes with the hash seed; the chosen target must not.
    source = """
from visualize_hits import _cap_to_top_targets
hits = [{'target_name': name, 'containment': 0.5} for name in ['C', 'B', 'A']]
selected = _cap_to_top_targets(hits, 1, {name: 1.0 for name in ['A', 'B', 'C']})
assert [hit['target_name'] for hit in selected] == ['A'], selected
"""
    result = subprocess.run([sys.executable, "-c", source], cwd=SCRIPTS,
                            env={**os.environ, "PYTHONHASHSEED": seed},
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
