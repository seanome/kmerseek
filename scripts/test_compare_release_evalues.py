"""Checks for the committed release comparison and the masking explanation."""
from collections import Counter
import csv
import gzip
import hashlib
import json
import math

import compare_release_evalues as comparison


def test_identical_inputs_and_decoy_parentage():
    folder = comparison.DATA / 'inputs'
    for name, expected in json.loads((folder / 'sha256.json').read_text()).items():
        assert hashlib.sha256((folder / name).read_bytes()).hexdigest() == expected
    queries = dict(comparison.read_fasta(folder / 'bcl_queries.fasta'))
    targets = dict(comparison.read_fasta(folder / 'bcl_targets.fasta'))
    metadata = json.loads((folder / 'metadata.json').read_text())
    assert len(queries) == 26 and len(targets) == 525
    assert len(set(targets.values())) == 525
    parents = Counter()
    for name, seq in targets.items():
        if metadata[name]['kind'] == 'decoy':
            parent = metadata[name]['parent']
            parents[parent] += 1
            assert Counter(zip(seq, seq[1:])) == Counter(zip(queries[parent], queries[parent][1:]))
    assert len(parents) == 25 and set(parents.values()) == {20}
    assert sum(qs != ts for _, qs in queries.items() for tn, ts in targets.items() if tn.startswith('real_')) == 625
    assert sum(metadata[tn]['parent'] != qn for qn in queries for tn in targets if tn.startswith('decoy_')) == 12500


def test_pair_summary_counts_and_exclusions():
    pairs = comparison.read_table('pairs.tsv.gz')
    counts = comparison.read_table('counts.tsv')
    metadata = json.loads((comparison.DATA / 'inputs/metadata.json').read_text())
    keys = [(r['dataset'], r['version'], r['alphabet'], r['mode'], r['mask'], r['query'], r['target']) for r in pairs]
    assert len(keys) == len(set(keys))
    for r in pairs:
        assert r['query'] != r['target']
        if r['dataset'] == 'bcl':
            assert metadata[r['target']]['parent'] != r['query']
    for row in counts:
        selected = [r for r in pairs if all(r[key] == row[key] for key in ('dataset','version','alphabet','mode','mask','kind'))]
        assert len(selected) == int(row['pairs_with_regions'])
        assert sum(float(r['evalue']) <= 10 for r in selected) == int(row['at_10'])
        assert sum(float(r['evalue']) <= 1 for r in selected) == int(row['at_1'])


def test_rust_masks_against_independent_window_counts():
    records = json.loads((comparison.DATA / 'masks.json').read_text())['sequences']
    for record in records.values():
        seq = record['sequence']
        entropies = [-sum(n/12 * math.log2(n/12) for n in Counter(seq[i:i+12]).values()) for i in range(len(seq)-11)]
        expected = [False] * len(seq)
        for i, h in enumerate(entropies):
            if h > 2.2:
                continue
            left = right = i
            while left and entropies[left-1] <= 2.5:
                left -= 1
            while right+1 < len(entropies) and entropies[right+1] <= 2.5:
                right += 1
            expected[left:right+12] = [True] * (right+12-left)
        assert record['mask'] == ''.join('1' if x else '0' for x in expected)


def test_dspp_seeds_and_measured_extension():
    data = json.loads((comparison.DATA / 'dspp-seeds.json').read_text())
    assert (data['seeds_without_masking'], data['seeds_after_homopolymer'], data['seeds_after_seg']) == (42, 3, 0)
    assert (data['query_masked_residues'], data['target_masked_residues']) == (60, 59)
    rows = json.loads((comparison.DATA / 'dspp-evalues.json').read_text())
    for version in ('0.5.0','0.6.0'):
        selected = {(r['mode'],r['mask']):r for r in rows if r['version']==version}
        assert selected['exact','none']['region_present']
        assert not selected['exact','homopolymer']['region_present']
        assert selected['extended','homopolymer']['evalue'] == selected['extended','none']['evalue']
        assert not selected['extended','seg']['region_present']
        assert not selected['exact','seg']['region_present']


def test_incomplete_job_is_rejected(tmp_path):
    import pytest
    with pytest.raises(ValueError, match='did not complete'):
        comparison.summarize(tmp_path)
