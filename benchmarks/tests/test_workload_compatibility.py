"""Regression tests for semantic input fingerprints and display-only recovery."""
import copy
from pathlib import Path
import shutil
import subprocess

import pytest

from benchmarks.xcoll.input_hashes import input_hashes, lhc_input_hashes, SEMANTIC_HASH_VERSION
from benchmarks.perf.metrics import load_config, workload_differences
from ci import pr_compare, rolling_physics
from dashboard import report

OLD = '10fb6746913e508d12f758d7596221b5ec3d8656eed96bd41ef2373acfd00989'
NEW = 'b136c1733c79b0f1438b4d041ec3ab75b6a85a8196663caabf9eacfaebe8272e'


def test_semantic_inputs(tmp_path):
    seq = tmp_path / 'seq.json'
    db = tmp_path / 'db.yaml'
    seq.write_text('{"element_names": ["a", "b"], "other": 1}')
    db.write_text('emittance: {X: 3.5e-6, y: 2.5e-6}\ncollimators: {a: {gap: 5}}\n')
    a = input_hashes(seq, db)
    seq.write_text('{"element_names":["a","b"],"other":1}')
    db.write_text('nemitt_y: 2.5e-06\nnemitt_x: 3.5e-06\n# Comment\ncollimators: {a: {gap: 5}}\n')
    b = input_hashes(seq, db)
    assert a['sequence_sha256'] != b['sequence_sha256']
    assert a['collimator_database_sha256'] != b['collimator_database_sha256']
    assert a['semantic_hash_version'] == SEMANTIC_HASH_VERSION
    assert not workload_differences(a, b, load_config())
    nested = lhc_input_hashes(seq, db)
    assert nested['hashes'][db.name] == b['collimator_database_sha256']
    assert nested['semantic_hashes'][db.name] == b['collimator_database_semantic_sha256']
    assert nested['semantic_hash_version'] == SEMANTIC_HASH_VERSION
    seq.write_text('{"other":1,"element_names":["b","a"]}')
    db.write_text('nemitt_x: 3.5e-6\nnemitt_y: 2.5e-6\ncollimators: {a: {gap: 6}}')
    c = input_hashes(seq, db)
    differences = workload_differences(a, c, load_config())
    assert len(differences) == 2
    assert all('_semantic_sha256:' in d for d in differences)


def test_semantic_structure(tmp_path):
    seq = tmp_path / 'seq.json'
    db = tmp_path / 'db.yaml'
    seq.write_text('{"elements":{"a":1,"b":2}}')
    text = 'families: [&F {gap: 5}]\ncollimators: {a: {<<: *F}, b: {gap: 6}}\n'
    db.write_text(text)
    a = input_hashes(seq, db)
    for changed in (text.replace('&F', '&G').replace('*F', '*G'),
                    text.replace('<<: *F', 'gap: 5'),
                    text.replace('a: {<<: *F}, b: {gap: 6}', 'b: {gap: 6}, a: {<<: *F}')):
        db.write_text(changed)
        assert workload_differences(a, input_hashes(seq, db), load_config())
    db.write_text(text)
    seq.write_text('{"elements":{"b":2,"a":1}}')
    assert workload_differences(a, input_hashes(seq, db), load_config())


def test_historical_hashes_and_protocol():
    cfg = load_config()
    a = {'collimator_database_sha256': OLD, 'protocol': 2}
    b = {'collimator_database_sha256': NEW, 'protocol': 2,
         'collimator_database_semantic_sha256': 'b' * 64}
    assert not workload_differences(a, b, cfg)
    assert not workload_differences(a, dict(a, collimator_database_semantic_sha256='a'*64), cfg)
    assert workload_differences(a, dict(b, collimator_database_sha256='c'*64), cfg)
    assert not workload_differences(dict(a, collimator_database_semantic_sha256='a'*64), b, cfg)
    versioned = dict(b, semantic_hash_version=1)
    assert workload_differences(dict(versioned, collimator_database_semantic_sha256='a'*64), versioned, cfg)
    changed = dict(versioned, collimator_database_sha256='c'*64)
    assert not workload_differences(versioned, changed, cfg)
    assert workload_differences(versioned, dict(changed, semantic_hash_version=2), cfg)
    assert not workload_differences(versioned, dict(versioned, semantic_hash_version=2), cfg)
    assert workload_differences(a, dict(b, protocol=3), cfg) == ('protocol: 2 -> 3',)


def test_recover_archived_ratios_without_mutating_physics():
    row = {'name': 'bench_example', 'base': .1, 'candidate': .125, 'delta': None,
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


def test_reclassify_archived_timing_without_relabelling_physics():
    row = {'name': 'bench_example', 'base': .1, 'candidate': .125, 'delta': 25.,
           'timing_status': 'Comparable',
           'base_workload': {'db_sha256': 'a', 'db_semantic_sha256': 's'},
           'candidate_workload': {'db_sha256': 'b', 'db_semantic_sha256': 's'},
           'pair': {'status': 'OK', 'details': []}}
    original = copy.deepcopy(row)
    result = report.prepare_pr_records([{'rows': [row]}], load_config())[0]['rows'][0]
    assert result['timing_status'] == 'Incompatible workload'
    assert result['saved_timing_status'] == 'Comparable'
    assert result['delta'] == 25.
    assert result['pair'] == original['pair']
    assert row == original
    recovered = dict(row, timing_status='Incompatible workload',
                     candidate_workload=dict(row['base_workload']))
    result = report.prepare_pr_records([{'rows': [recovered]}], load_config())[0]['rows'][0]
    assert result['timing_status'] == 'Equivalent workload (recovered)'
    assert result['saved_timing_status'] == 'Incompatible workload'


def test_compact_history_retains_input_fingerprints():
    data = {'benchmarks': [{'extra_info': {'sequence_sha256': 'a',
                                         'sequence_semantic_sha256': 'b'}}]}
    result = rolling_physics.compact_history(data, load_config())
    assert result['benchmarks'][0]['extra_info'] == {'sequence_sha256': 'a',
                                                     'sequence_semantic_sha256': 'b'}


@pytest.mark.skipif(shutil.which('node') is None, reason='Node.js not available')
def test_dashboard_workload_policy_and_pr_groups():
    template = (Path(__file__).resolve().parents[2] / '.github/dashboard/dashboard.html').read_text()
    compare = template[template.index('function workloadDifferences('):template.index('const nameShort=')]
    pr = template[template.index('function qualifiedPRTiming('):template.index('function fillPRs(')]
    checks = r"""
const assert=require('node:assert/strict');
const a={protocol:2,db_sha256:'old',db_semantic_sha256:'same',semantic_hash_version:1};
const b={protocol:2,db_sha256:'new',db_semantic_sha256:'same',semantic_hash_version:1};
assert.equal(workloadDifferences(a,b).length,0);
assert.equal(workloadDifferences(a,{...b,semantic_hash_version:2}).length,1);
assert.equal(workloadDifferences(a,{...a,semantic_hash_version:2}).length,0);
assert.equal(workloadDifferences(a,{...a,db_semantic_sha256:'other'}).length,1);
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


def test_gzip_sequence_fingerprints(tmp_path):
    import gzip

    seq = tmp_path / 'seq.json'
    compressed = tmp_path / 'seq.json.gz'
    db = tmp_path / 'coll.yaml'
    payload = b'{"elements": {}, "element_names": []}\n'
    seq.write_bytes(payload)
    compressed.write_bytes(gzip.compress(payload, mtime=0))
    db.write_text('nemitt_x: 3.5e-6\nnemitt_y: 3.5e-6\n')
    assert input_hashes(seq, db) == input_hashes(compressed, db)
    assert lhc_input_hashes(seq, db) == lhc_input_hashes(compressed, db)
