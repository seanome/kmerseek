"""Adversarial checks for the release container result validator; no searches run here."""

import csv
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

SCRIPTS = Path(__file__).parent
FIXTURE = SCRIPTS / 'testdata/ced9_vs_bcl2_25.hp.k12.search.csv'


def write_rows(path, rows):
    with path.open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


@pytest.mark.parametrize('mutation', [None, 'coordinate', 'evalue', 'duplicate',
                                     'alphabet', 'ksize', 'commit'])
def test_release_validator_rejects_corrupted_results(tmp_path, mutation):
    # The same real fixture supplies test rows; alphabet metadata is varied only to
    # exercise the validator. This is not a three-alphabet search benchmark.
    with FIXTURE.open() as handle:
        original = list(csv.DictReader(handle))
    (tmp_path / 'scripts/testdata').mkdir(parents=True)
    (tmp_path / 'scripts/testdata' / FIXTURE.name).write_bytes(FIXTURE.read_bytes())
    (tmp_path / 'fixture.csv').write_bytes(FIXTURE.read_bytes())
    labels = {'org.opencontainers.image.version': '0.6.0',
              'org.opencontainers.image.revision': '7adb89aa9c011fbe3d2e28b052d59ab53cc590d2'}
    if mutation == 'commit':
        labels['org.opencontainers.image.revision'] = 'wrong-commit'
    (tmp_path / 'image-metadata.json').write_text(json.dumps(
        {'data': {'attributes': {'labels': labels}}}))
    selected = {r['target_md5'] for r in original if float(r['region_evalue']) <= 10}
    for alphabet, ksize in [('hp_lehninger2', 12), ('gbmr4', 10), ('protein20', 5)]:
        rows = [{**r, 'moltype': alphabet, 'ksize': str(ksize)} for r in original]
        kept = [dict(r) for r in rows if r['target_md5'] in selected]
        if alphabet == 'protein20':
            if mutation == 'coordinate':
                kept[0]['region_start'] = '999999'
            elif mutation == 'evalue':
                kept[0]['region_evalue'] = '999999'
            elif mutation == 'duplicate':
                kept[1] = dict(kept[0])
            elif mutation == 'alphabet':
                for r in rows + kept:
                    r['moltype'] = 'hp_lehninger2'
            elif mutation == 'ksize':
                for r in rows + kept:
                    r['ksize'] = '12'
        write_rows(tmp_path / f'{alphabet}.all.csv', rows)
        write_rows(tmp_path / f'{alphabet}.default.csv', kept)
    result = subprocess.run([sys.executable, str(SCRIPTS / 'check_release_image.py'),
                             str(tmp_path), '0.6.0',
                             '7adb89aa9c011fbe3d2e28b052d59ab53cc590d2'], capture_output=True, text=True)
    if mutation is None:
        assert result.returncode == 0, result.stderr
        assert 'Exact fixture: 331 rows, 25 targets' in result.stdout
    else:
        assert result.returncode != 0, mutation


def test_release_shell_rejects_mutable_image_tag(tmp_path):
    result = subprocess.run(['bash', str(SCRIPTS / 'check_release_image.sh'),
                             str(tmp_path), 'docker://olgabot/kmerseek:0.6.0', '0.6.0',
                             '7adb89aa9c011fbe3d2e28b052d59ab53cc590d2'],
                            capture_output=True, text=True)
    assert result.returncode != 0
    assert 'immutable Docker digest' in result.stderr


@pytest.mark.parametrize('status,message,passes', [
    (2, 'error: invalid --max-evalue: `0` must be above 0', True),
    (137, 'FATAL: container runtime failed', False),
    (2, 'FATAL: container runtime failed', False),
    (0, 'error: invalid --max-evalue: `0` must be above 0', False),
])
def test_invalid_cutoff_guard_requires_parser_error(tmp_path, status, message, passes):
    script = (SCRIPTS / 'check_release_image.sh').read_text()
    guard = script.split('# Invalid cutoffs must fail before any search runs.\n', 1)[1]
    guard = guard.split('\nfi\n', 1)[0] + '\nfi\n'
    stub = 'ks() { printf "%s\\n" "$FAKE_MESSAGE"; return "$FAKE_STATUS"; }\n'
    result = subprocess.run(['bash', '-ue', '-c', stub + guard],
                            env={**os.environ, 'OUT': str(tmp_path), 'QUERY': 'unused',
                                 'FAKE_STATUS': str(status), 'FAKE_MESSAGE': message},
                            capture_output=True, text=True)
    assert (result.returncode == 0) == passes, result.stdout + result.stderr
