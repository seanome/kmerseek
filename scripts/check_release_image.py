"""Validate a release image smoke test against the pinned fixture.

Usage: check_release_image.py <result folder> <expected version> <expected source commit>
"""

from collections import Counter
import csv
import json
import math
import sys
from pathlib import Path
root, version, commit = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
metadata = json.loads((root / 'image-metadata.json').read_text())
labels = metadata['data']['attributes']['labels']
assert labels['org.opencontainers.image.revision'] == commit
assert labels['org.opencontainers.image.version'] == version
def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle))
def pairs(data):
    return {(r['query_md5'],r['target_md5']) for r in data}
for alphabet, ksize in (('hp_lehninger2',12),('gbmr4',10),('protein20',5)):
    all_rows = rows(root / f'{alphabet}.all.csv')
    kept = rows(root / f'{alphabet}.default.csv')
    assert all_rows and kept, (alphabet, 'empty results')
    assert {(r['moltype'], int(r['ksize']), int(r['scaled'])) for r in all_rows + kept} == {(alphabet, ksize, 1)}
    assert {r['pr_same_from'] for r in all_rows} == {'region-length-scaled'}
    assert all(r['query_md5'] != r['target_md5'] for r in all_rows)
    best = {}
    for r in all_rows:
        p = (r['query_md5'],r['target_md5'])
        value = float(r['region_evalue']) if r['region_evalue'] else math.inf
        best[p] = min(best.get(p,math.inf),value)
    expected = {p for p,e in best.items() if e <= 10}
    assert pairs(kept) == expected, (alphabet,pairs(kept),expected)
    row_key = lambda r: tuple(sorted(r.items()))
    assert Counter(map(row_key, kept)) == Counter(row_key(r) for r in all_rows
                                                  if (r['query_md5'],r['target_md5']) in expected)
    assert not {'query_poisson_pvalue','region_poisson_score','region_tail_probability'} & all_rows[0].keys()
    print(f'{alphabet}: {len(pairs(kept))}/{len(pairs(all_rows))} pairs retained; default cutoff and complete pair output correct')
actual = rows(root/'fixture.csv')
expected = rows(root/'scripts/testdata/ced9_vs_bcl2_25.hp.k12.search.csv')
key = lambda r: (r['query_md5'],r['target_md5'],r['region_start'],r['region_end'],r['target_start'],r['target_end'])
a = sorted(actual,key=key); e = sorted(expected,key=key)
assert len(a)==len(e)==331
assert len({r['target_name'] for r in a})==25
for ar,er in zip(a,e):
    assert key(ar)==key(er),(key(ar),key(er))
    assert ar['region_evalue_source']=='run_step'
    assert math.isclose(float(ar['region_evalue']),float(er['region_evalue']),rel_tol=1e-9,abs_tol=1e-12)
print('Exact fixture: 331 rows, 25 targets, all run_step; coordinates and E-values match committed fixture')
