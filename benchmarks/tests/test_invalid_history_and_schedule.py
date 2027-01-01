"""Regression tests for the debug artefact and delayed daily measurements."""
import gzip
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from dashboard import report
from ci import rolling_physics, pr_compare
from benchmarks.perf.metrics import load_config


CFC_HIT = 'bench_everest.py::bench_collimator_cfc_hit_1M'


def sample(profile='full', day='2026-12-09', measured=None, run='123', lost=.675234):
    return {'datetime': measured or day+'T12:00:00+00:00',
            'testbed': 'cern-openstack-xcoll-cpu-v1',
            'machine_info': {'system': 'Linux', 'processor': 'Xeon'},
            'xsuite_versions': {'xcoll': '0.13.2', 'xtrack': '0.119.4'},
            'ci': {'run_id': run, 'run_attempt': 1, 'source_sha': 'a'*40,
                   'source_branch': 'main', 'profile': profile, 'trigger': 'schedule',
                   'physical_host': 'cern-openstack-xcoll-vm-v1',
                   'workflow_created_at': day+'T03:00:00+00:00'},
            'benchmarks': [{'fullname': CFC_HIT if profile == 'full' else profile,
                            'stats': {'median': 11.358 if lost == 0 else 1.365},
                            'extra_info': {'lost_fraction': lost, 'protocol': 2}}]}


def write(tmp_path, name, obj):
    p = tmp_path / name
    p.write_text(json.dumps(obj))
    return p


def test_invalid_is_visible_and_baseline_recovers(tmp_path):
    bad = sample(lost=0)
    good = sample(run='124')
    bad['benchmarks'].append({'fullname': 'other', 'stats': {'median': 1},
                              'extra_info': {'lost_fraction': 0}})
    bad_path = write(tmp_path, 'bad.json', bad)
    good_path = write(tmp_path, 'good.json', good)
    (run,) = report.read_runs([bad_path])
    assert run['entries'][0]['invalid']
    assert run['entries'][0]['physics']['status'] == 'INVALID'
    assert not run['entries'][1]['invalid']
    # Simulate the old baseline, in which the poisoned entry was saved.
    baseline = tmp_path / 'old.gz'
    with gzip.open(baseline, 'wt') as f:
        json.dump({'testbed': bad['testbed'], 'profile': 'full',
                   'benchmarks': bad['benchmarks']}, f)
    filtered = rolling_physics._read_baseline(baseline, load_config())
    assert [e['fullname'] for e in filtered['benchmarks']] == ['other']
    assert rolling_physics.process(good_path, previous=baseline)[CFC_HIT]['status'] == 'BASELINE'
    row = next(r for r in pr_compare.compare(good, bad) if r['name'] == CFC_HIT)
    assert row['delta'] is None and row['pair'].status == 'INVALID'
    new = tmp_path / 'new.gz'
    assert rolling_physics.process(bad_path, baseline_out=new)[CFC_HIT]['status'] == 'INVALID'
    assert all(e['fullname'] != CFC_HIT for e in rolling_physics._read_baseline(new)['benchmarks'])


def test_midnight_and_dependency_changes(tmp_path):
    a = sample(run='123')
    b = sample('fluka', measured='2026-12-09T19:00:00+00:00', run='124')
    c = sample('geant4', measured='2026-12-10T00:00:34+00:00', run='125')
    b['xsuite_versions']['xtrack'] = c['xsuite_versions']['xtrack'] = '0.120.0'
    del c['ci']['workflow_created_at']
    write(tmp_path, 'workflow-dates.json', {'125': '2026-12-09T23:48:34+00:00'})
    d = sample(day='2026-12-10', run='126')
    d['xsuite_versions']['xtrack'] = '0.120.0'
    for n, obj in enumerate((a,b,c,d)):
        write(tmp_path, f'run-{n}.json', obj)
    first, second = report.read_runs([tmp_path], online=True)
    assert first['schedule_day'] == '2026-12-09'
    assert len(first['components']) == 3 and first['mixed_dependencies']
    assert first['datetime'].startswith('2026-12-10')
    assert second['schedule_day'] == '2026-12-10'
    assert any('xtrack: 0.119.4 -> 0.120.0' in diff for diff in second['dependency_changes'])
