"""Regression tests for semantic input fingerprints and display-only recovery."""
import copy
import json
from pathlib import Path
import shutil
import subprocess

import pytest

from benchmarks.input_hashes import input_hashes
from benchmarks.perf.metrics import load_config, workload_differences
from benchmarks.perf import pr_compare, report, rolling_physics

OLD = '10fb6746913e508d12f758d7596221b5ec3d8656eed96bd41ef2373acfd00989'
NEW = 'b136c1733c79b0f1438b4d041ec3ab75b6a85a8196663caabf9eacfaebe8272e'


def test_semantic_inputs(tmp_path):
    seq = tmp_path / 'seq.json'
    db = tmp_path / 'db.yaml'
    seq.write_text('{"element_names": ["a", "b"], "other": 1}')
    db.write_text('emittance: {X: 3.5e-6, y: 2.5e-6}\ncollimators: {a: {gap: 5}}\n')
    a = input_hashes(seq, db)
    seq.write_text('{"other":1,"element_names":["a","b"]}')
    db.write_text(json.dumps({'nemitt_y': 2.5e-6, 'nemitt_x': 3.5e-6,
                              'collimators': {'a': {'gap': 5}}}))
    b = input_hashes(seq, db)
    assert a['sequence_sha256'] != b['sequence_sha256']
    assert a['collimator_database_sha256'] != b['collimator_database_sha256']
    assert not workload_differences(a, b, load_config())
    seq.write_text('{"other":1,"element_names":["b","a"]}')
    db.write_text('nemitt_x: 3.5e-6\nnemitt_y: 2.5e-6\ncollimators: {a: {gap: 6}}')
    c = input_hashes(seq, db)
    differences = workload_differences(a, c, load_config())
    assert len(differences) == 2
    assert all('_semantic_sha256:' in d for d in differences)


def test_historical_hashes_and_protocol():
    cfg = load_config()
    a = {'collimator_database_sha256': OLD, 'protocol': 2}
    b = {'collimator_database_sha256': NEW, 'protocol': 2,
         'collimator_database_semantic_sha256': 'b' * 64}
    assert not workload_differences(a, b, cfg)
    assert not workload_differences(a, dict(a, collimator_database_semantic_sha256='a'*64), cfg)
    assert workload_differences(a, dict(b, collimator_database_sha256='c'*64), cfg)
    assert workload_differences(dict(a, collimator_database_semantic_sha256='a'*64), b, cfg)
    assert workload_differences(a, dict(b, protocol=3), cfg) == ('protocol: 2 -> 3',)


def test_recover_archived_ratios_without_mutating_physics():
    row = {'base': .1, 'candidate': .125, 'delta': None,
           'timing_status': 'Incompatible workload',
           'base_workload': {'collimator_database_sha256': OLD},
           'candidate_workload': {'collimator_database_sha256': NEW},
           'pair': {'status': 'INCOMPATIBLE', 'details': []}}
    changed = dict(row, candidate_workload={'collimator_database_sha256': 'c'*64})
    invalid = dict(row, candidate=0.)
    missing = dict(row, candidate_workload=None)
    records = [{'rows': [row, changed, invalid, missing]}, {'kind': 'physics', 'rows': []}]
    original = copy.deepcopy(records)
    result = report.prepare_pr_records(records, load_config())
    recovered, qualified, bad, unknown = result[0]['rows']
    assert recovered['delta'] == pytest.approx(25)
    assert recovered['timing_status'] == 'Equivalent workload (recovered)'
    assert recovered['saved_timing_status'] == 'Incompatible workload'
    assert recovered['pair'] == row['pair']
    assert qualified['delta'] == pytest.approx(25)
    assert qualified['timing_status'] == 'Incompatible workload'
    assert qualified['workload_differences']
    assert bad['delta'] is None
    assert unknown['timing_status'] == 'Incompatible workload'
    assert records == original


def test_compact_history_retains_input_fingerprints():
    data = {'benchmarks': [{'extra_info': {'sequence_sha256': 'a',
                                         'sequence_semantic_sha256': 'b'}}]}
    result = rolling_physics.compact_history(data, load_config())
    assert result['benchmarks'][0]['extra_info'] == {'sequence_sha256': 'a',
                                                     'sequence_semantic_sha256': 'b'}


@pytest.mark.skipif(shutil.which('node') is None, reason='Node.js not available')
def test_dashboard_workload_policy_and_pr_groups():
    template = (Path(__file__).resolve().parents[1] / 'perf/templates/dashboard.html').read_text()
    compare = template[template.index('function workloadDifferences('):template.index('const nameShort=')]
    pr = template[template.index('function qualifiedPRTiming('):template.index('function fillPRs(')]
    checks = r"""
const assert=require('node:assert/strict');
const a={protocol:2,db_sha256:'old',db_semantic_sha256:'same'};
const b={protocol:2,db_sha256:'new',db_semantic_sha256:'same'};
assert.equal(workloadDifferences(a,b).length,0);
assert.equal(workloadDifferences(a,{...b,protocol:3}).length,1);
assert.equal(workloadDifferences({protocol:2,db_sha256:'old'},a).length,0);
assert.equal(workloadDifferences(a,{...b,db_semantic_sha256:'other'}).length,1);
assert.equal(workloadDifferences({a:{x:1,y:2}},{a:{y:2,x:1}}).length,0);
const groups=prStateGroups([{pr:1,pr_state:'open'},{pr:3,pr_state:'merged'},
 {pr:2,pr_state:'closed'},{pr:1,pr_state:'open'},{pr:4}]);
assert.deepEqual(groups.open.map(x=>x.n),[1]);
assert.deepEqual(groups.closed.map(x=>x.n),[3,2]);
assert.deepEqual(groups.unknown.map(x=>x.n),[4]);
const s=benchmarkPROverview({rows:[{delta:25,timing_status:'Incompatible workload'},
 {delta:0,timing_status:'Comparable',pair:{status:'OK'}}]});
assert.equal(s.slow,0);assert.equal(s.qualified,1);assert.equal(s.comparable,1);
assert.equal(s.status[0],'Workload changes');
"""
    subprocess.run(['node', '-e', compare + pr + checks], check=True, capture_output=True, text=True)
