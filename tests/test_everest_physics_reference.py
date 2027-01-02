# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #
"""CPU physics regression against an accepted (or explicitly selected) reference.

If the codebase has changed and the references will no longer match, one can
regenerate them by running (from the Xcoll root on a clean checkout):

    ts=$(date "+%Y%m%d-%H%M%S")
    python -m benchmarks.perf.prebuild_cpu --skip-tpsa --skip-synrad --n-threads 12 --clear-existing
    python benchmarks/xcoll/everest_compare_physics.py collect --checkout "$PWD" --use-prebuilt \
        --output /tmp/everest-physics-$ts \
        --particles 20000 --lhc-particles 20000 --turns 10 \
        --case-particles block-tungsten-26gev=500000 \
        --case-particles crystal-amorphous-26gev=100000 \
        --case-particles block-cfc-7000gev=100000

validate it:

    XCOLL_EVEREST_PHYSICS_REFERENCE=/tmp/everest-physics-$ts \
    XCOLL_EVEREST_PHYSICS_FULL_MATRIX=1 \
    XCOLL_EVEREST_PHYSICS_USE_PREBUILT=1 \
    python -m pytest tests/test_everest_physics_reference.py \
        -v --durations=0

and finally store it permanently if it is correct:

    mv /tmp/everest-physics-$ts tests/data/everest_physics_reference
"""


import os
import re
import sys
import json
import pytest
import numpy as np
from pathlib import Path
from zipfile import ZipFile
from types import SimpleNamespace


import xobjects as xo
import xcoll as xc

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'benchmarks' / 'xcoll'))
from everest_compare_physics import (
    collect, compare, case_specs, load_manifest, snapshot_info,
    DEFAULT_REFERENCE, DEFAULT_PHYSICS_DATA, ELEMENT_ENERGIES, LHC_ENERGIES,
    environment_metadata, environment_differences, assert_compatible,
    lhc_start_names,
)
import everest_snapshot_storage as storage
from everest_interaction_statistics import paired_statistics
from everest_initial_particles import (
    ARRAY_DTYPES, SCALAR_DTYPES, initial_snapshot, initial_digest,
    restore_initial, read_initial
)


# Physics-reference infrastructure tests must also be collected by marker.
pytestmark = pytest.mark.everest


@pytest.fixture(scope='session')
def physics_context():
    return xo.ContextCpu()


@pytest.fixture(scope='session')
def physics_use_prebuilt():
    use_prebuilt = os.environ.get('XCOLL_EVEREST_PHYSICS_USE_PREBUILT', '1')
    if use_prebuilt not in {'0', '1'}:
        raise ValueError('XCOLL_EVEREST_PHYSICS_USE_PREBUILT must be 0 or 1')
    return use_prebuilt == '1'


def pytest_generate_tests(metafunc):
    if 'physics_case' not in metafunc.fixturenames:
        return
    configured = os.environ.get('XCOLL_EVEREST_PHYSICS_REFERENCE')
    path = Path(configured).expanduser().resolve() if configured else DEFAULT_REFERENCE
    if not configured and not path.exists():
        # Bootstrap only: once committed, the default is always exercised.
        metafunc.parametrize('physics_case', [pytest.param(None, marks=pytest.mark.skip(
            reason='No committed physics reference yet; generate one or set '
                   'XCOLL_EVEREST_PHYSICS_REFERENCE'))])
        return
    try:
        manifest = load_manifest(path)
        reporter = metafunc.config.pluginmanager.get_plugin('terminalreporter')
        for difference in environment_differences(manifest, environment_metadata()):
            message = f'Physics reference environment difference (informational): {difference}'
            if reporter is not None:
                reporter.write_line(message)
            else:
                print(message)
        sha = manifest['sha']
        expected_sha = os.environ.get('XCOLL_EVEREST_PHYSICS_REF_SHA')
        if not re.fullmatch('[0-9a-f]{40}', sha):
            raise ValueError(f'Invalid reference commit: {sha}')
        if expected_sha is not None and sha != expected_sha:
            raise ValueError(f'Expected reference {expected_sha}, got {sha}')
        # External references may intentionally contain a subset, but the
        # permanent reference and CI must always cover the complete matrix.
        if not configured or os.environ.get('XCOLL_EVEREST_PHYSICS_FULL_MATRIX') == '1':
            full = {case for case, _ in case_specs(SimpleNamespace(
                cases=None, element_energies=ELEMENT_ENERGIES,
                lhc_energies=LHC_ENERGIES, beam=[1, 2], plane=['H', 'V'],
                crystal_modes=[False, True]))}
            if set(manifest['cases']) != full:
                raise ValueError(f'Incomplete full physics matrix: {full ^ set(manifest["cases"])}')
        cases = [pytest.param((path, case, snapshot_info(path, case, manifest)), id=case)
                 for case in manifest['cases']]
    except (OSError, ValueError, KeyError, TypeError) as exc:
        raise pytest.UsageError(f'Invalid physics reference {path}: {exc}') from exc
    metafunc.parametrize('physics_case', cases)


@pytest.mark.everest
@pytest.mark.longtest
def test_everest_physics_against_reference(physics_case, tmp_path, physics_context,
                                           physics_use_prebuilt):
    reference, case, info = physics_case
    n = info['n']
    energy = info['energy_gev']
    candidate = tmp_path / 'candidate'
    # CI runs this trusted harness from main while importing the separately
    # pinned candidate package. Local tests still use their own checkout.
    checkout = Path(os.environ.get('XCOLL_EVEREST_PHYSICS_CHECKOUT',
                                   Path(xc.__file__).resolve().parents[1])).resolve()
    args = SimpleNamespace(
        checkout=checkout, output=candidate, input_reference=reference,
        data=DEFAULT_PHYSICS_DATA, cases=[info['family']],
        particles=n, lhc_particles=n, turns=info.get('turns', 10),
        element_energies=[energy], lhc_energies=[energy],
        beam=[info.get('beam', 1)], plane=[info.get('plane', 'H')],
        crystal_modes=[info.get('crystals', False)], interpolation=info.get('interpolation', 0.2),
        events_per_particle=info.get('events_per_particle', 12),
    )
    collect(args, allow_dirty=True, context=physics_context,
            use_prebuilt=physics_use_prebuilt)
    result = compare(SimpleNamespace(base=reference, candidate=candidate,
                     fraction_tol=0.01, ks_tol=0.02, map_tol=0.05), cases=[case],
                     allow_installed=not (checkout / '.git').exists())
    assert result == 0, f'Physics regression screening failed for {case} against {info["sha"]}'


# Two tests for the everest interaction statistics functions

def test_paired_interaction_statistics():
    ref = np.zeros(100_000)
    ref[:500] = 1
    candidate = ref.copy()
    candidate[500:510] = 1
    result = paired_statistics(ref, candidate)
    assert np.isclose(result['difference'], 10 / 100_000)
    # The variance comes from the ten changed primaries,
    # not all 1,010 recorded events.
    expected = np.sqrt(0.0001 * (1 - 0.0001) / 99_999)
    assert np.isclose(result['stderr'], expected)


def test_channelling_segment_splitting():
    ref_pid = np.array([0, 1])
    ref_ds = np.array([0.0015, 0.0010])
    new_pid = np.array([0, 0, 0, 1, 1])
    new_ds = np.array([0.0005, 0.0005, 0.0005, 0.0005, 0.0005])
    ref = np.bincount(ref_pid, weights=ref_ds, minlength=100)
    new = np.bincount(new_pid, weights=new_ds, minlength=100)
    result = paired_statistics(ref, new)
    assert result['difference'] < 1e-15


def test_initial_particles_roundtrip(tmp_path, physics_context, physics_use_prebuilt):
    """Public Particles reconstruction preserves inputs and RNG exactly."""
    import xpart as xp
    with xo.settings.override(force_kernel_compilation=not physics_use_prebuilt):
        p = xp.Particles(p0c=450e9, x=[1e-3, 2e-3, 3e-3],
                         px=[1e-6, -2e-6, 3e-6], delta=[0., 1e-4, -2e-4],
                         s=[10., 10., 10.], at_element=2, at_turn=3,
                         start_tracking_at_element=2, _context=physics_context)
        p._init_random_number_generator(seeds=np.array([1, 2, 3], dtype=np.uint32))
        initial = initial_snapshot(p, 3)
        digest = initial_digest(initial, 3)
        path = tmp_path / 'inputs.npz'
        np.savez_compressed(path, **initial)
        info = {'n': 3, 'case': 'test', 'input_sha256': digest}
        with np.load(path, allow_pickle=False) as z:
            loaded = read_initial(z, info)
        restored = restore_initial(loaded, 3, physics_context)
        assert initial_digest(initial_snapshot(restored, 3), 3) == digest
        assert restored.start_tracking_at_element == 2
        loaded['initial_px'][0] += 1e-9
        with pytest.raises(ValueError, match='digest mismatch'):
            read_initial(loaded, info)


def test_physics_environment_is_informational():
    ref = dict(case='test', n=2, input_sha256='abc', sha='a',
               python='3.12', deps={'xtrack': '1'}, platform={'system': 'Darwin'})
    new = dict(ref, sha='b', python='3.14', deps={'xtrack': '2'},
               platform={'system': 'Linux'})
    assert len(environment_differences(ref, new)) == 3
    assert_compatible(ref, new)
    with pytest.raises(ValueError, match='Incompatible physical inputs'):
        assert_compatible(ref, dict(new, input_sha256='changed'))
    with pytest.raises(ValueError, match='Incompatible physical inputs'):
        assert_compatible(ref, dict(new, n=3))


def test_physics_file_fingerprints():
    raw = {'db.yaml': 'a'*64, 'line.json': 'b'*64}
    semantic = {'db.yaml': 'c'*64, 'line.json': 'd'*64}
    ref = dict(case='lhc', n=2, input_sha256='particles', hashes=raw,
               semantic_hashes=semantic, semantic_hash_version=1)
    new = dict(ref, hashes=dict(raw, **{'db.yaml': 'e'*64}))
    assert_compatible(ref, new)
    assert_compatible(new, ref)
    legacy = {k: v for k, v in ref.items() if not k.startswith('semantic_')}
    assert_compatible(legacy, ref)
    assert_compatible(ref, dict(ref, semantic_hash_version=2))
    for bad in (dict(new, semantic_hash_version=2),
                dict(new, semantic_hashes=dict(semantic, **{'db.yaml': 'f'*64})),
                dict(ref, semantic_hashes=dict(semantic, **{'line.json': 'f'*64})),
                dict(new, input_sha256='different'), dict(new, n=3),
                legacy | {'hashes': new['hashes']}):
        with pytest.raises(ValueError, match='Incompatible physical inputs'):
            assert_compatible(ref, bad)
    for bad in (dict(ref, semantic_hashes={'db.yaml': 'c'*64}),
                dict(ref, semantic_hash_version=None),
                dict(ref, semantic_hash_version=True)):
        with pytest.raises(ValueError, match='Invalid semantic file fingerprints'):
            assert_compatible(ref, bad)
    assert ref['hashes'] == raw and ref['semantic_hashes'] == semantic


def test_initial_tracking_location_guard():
    initial = {'initial_at_element': np.array([1, 1]),
               'initial_start_tracking_at_element': np.array(1)}
    line = SimpleNamespace(element_names=['a', 'tcp', 'b'])
    assert lhc_start_names(line, initial) == dict(at_element='tcp', start_tracking_at_element='tcp')
    with pytest.raises(ValueError, match='single valid'):
        lhc_start_names(line, dict(initial, initial_at_element=np.array([1, 2])))


# ===================================================================
# === Unit tests of the portable compact physics reference format ===
# ===================================================================

def make_initial(n):
    # Explicit synthetic inputs; the real Xtrack round trip is tested separately.
    arrays = {f'initial_{key}': np.zeros(n, dtype=dtype)
              for key, dtype in ARRAY_DTYPES.items()}
    arrays.update({f'initial_{key}': np.zeros((), dtype=dtype)
                   for key, dtype in SCALAR_DTYPES.items()})
    arrays['initial_particle_id'][:] = np.arange(n)
    arrays['initial_parent_particle_id'][:] = np.arange(n)
    arrays['initial_state'][:] = 1
    arrays['initial_p0c'][:] = 26e9
    arrays['initial_px'][:] = np.arange(n) * 1e-6
    for i in range(1, 5):
        arrays[f'initial__rng_s{i}'][:] = np.arange(n) + i * 100
    return arrays


def input_info(initial, n):
    return dict(n=n, case='test', input_sha256=initial_digest(initial, n))


def test_shared_initial_chunks(tmp_path, monkeypatch):
    monkeypatch.setattr(storage, 'CHUNK_SIZE', 4)
    small, large = make_initial(8), make_initial(12)
    large['initial_y'][:] = 1.0  # a genuine difference must not be deduplicated
    a = storage.store_initial(tmp_path, small, 8)
    b = storage.store_initial(tmp_path, large, 12)
    ar, br = json.loads(a.item()), json.loads(b.item())
    assert ar['initial__rng_s1'] == br['initial__rng_s1'][:2]
    assert ar['initial_px'] == br['initial_px'][:2]
    assert ar['initial_y'] != br['initial_y'][:2]
    # Equal arrays are shared even between different fields, e.g. IDs.
    assert ar['initial_particle_id'] == ar['initial_parent_particle_id']
    with ZipFile(tmp_path / storage.BANK_PATH) as bank:
        expected = {key + '.npy' for refs in (ar, br)
                    for keys in refs.values() for key in keys}
        assert {name.split('.')[0] + '.npy' for name in bank.namelist()} == expected
        assert len(bank.namelist()) == len(expected)
    for data, refs, n in ((small, a, 8), (large, b, 12)):
        restored = storage.load_initial(tmp_path, {'initial_refs': refs}, input_info(data, n))
        for key in data:
            np.testing.assert_array_equal(data[key], restored[key])
    # A valid but wrong chunk reference must fail the full-input digest check.
    ar['initial_y'] = br['initial_y'][:2]
    with pytest.raises(ValueError, match='digest mismatch'):
        storage.load_initial(tmp_path, {'initial_refs': np.array(json.dumps(ar))},
                             input_info(small, 8))


def make_final(initial, state):
    n = len(state)
    result = dict(state=np.array(state), at_element=np.arange(n), particle_id=np.arange(n))
    result.update({key: np.arange(n, dtype=float) + i
                   for i, key in enumerate((*storage.SURVIVOR_FIELDS, 'zeta', 's'))})
    result['kick_x'] = result['px'] - initial['initial_px']
    return result


@pytest.mark.parametrize('state', [[1, -1, 1, -2], [-1, -1, -1, -1], [1, 1, 1, 1]])
def test_compact_survivors(state):
    n = len(state)
    initial = make_initial(n)
    full = make_final(initial, state)
    compact = storage.compact_final(full, n)
    ids, result = storage.survivor_data(compact, initial, n)
    np.testing.assert_array_equal(ids, np.flatnonzero(full['state'] > 0))
    assert set(compact) == {'state', 'at_element',
                            *(f'survivor_{key}' for key in storage.SURVIVOR_FIELDS)}
    for key in result:
        np.testing.assert_array_equal(result[key], full[key][ids])
    np.testing.assert_array_equal(compact['state'], full['state'])
    np.testing.assert_array_equal(compact['at_element'], full['at_element'])


def test_snapshot_particles_reorders_ids():
    from everest_compare_physics import snapshot_particles
    initial = make_initial(4)
    full = make_final(initial, [1, -1, 1, -2])
    order = np.array([3, 2, 0, 1])
    particles = SimpleNamespace(**{key: value[order] for key, value in full.items()},
                                _context=SimpleNamespace(nparray_from_context_array=np.asarray))
    result = snapshot_particles(particles, 4)
    expected = storage.compact_final(full, 4)
    for key in expected:
        np.testing.assert_array_equal(result[key], expected[key])


def test_migrate_v4(tmp_path):
    from everest_compare_physics import compact_reference, compare, load_manifest
    source = tmp_path / 'old'
    source.mkdir()
    case = 'block-cfc-26gev'
    n = 4
    initial = make_initial(n)
    final = make_final(initial, [1, -1, 1, -2])
    provenance = dict(sha='a' * 40, python='3.12.0', deps={}, platform={'system': 'test'})
    manifest = dict(workload_version=4, cases=[case], **provenance)
    info = dict(input_info(initial, n), case=case, family='block-cfc',
                energy_gev=26, p0c=26e9, workload_version=4, **provenance)
    events = dict(event_code=np.array([16]), event_name=np.array(['Single Diffractive']),
                  event_n=np.array([2]), event_count_by_particle=np.array([[1, 0, 1, 0]], dtype=np.uint32),
                  event_length_code=np.array([], dtype=np.int64),
                  event_length_by_particle=np.empty((0, n)), deposited_energy=np.array(0.0))
    path = source / f'{case}.npz'
    np.savez_compressed(path, **initial, **final, **events, info=np.array(json.dumps(info)))
    (source / 'reference.json').write_text(json.dumps(manifest))
    original = path.read_bytes()
    output = tmp_path / 'new'
    compact_reference(source, output)
    assert path.read_bytes() == original
    assert load_manifest(output) == dict(manifest, workload_version=5, input_storage_version=storage.INPUT_STORAGE_VERSION)
    assert compare(SimpleNamespace(base=output, candidate=output,
                                   fraction_tol=0.01, ks_tol=0.02, map_tol=0.05)) == 0
    with np.load(output / path.name, allow_pickle=False) as new:
        assert json.loads(new['info'].item()) == dict(info, workload_version=5)
        assert set(new.files) == {'info', 'initial_refs', *events,
                                 *storage.compact_final(final, n)}
    # A corrupted original kick must not silently produce a migrated reference.
    final['kick_x'][0] += 1
    np.savez_compressed(path, **initial, **final, **events, info=np.array(json.dumps(info)))
    invalid = tmp_path / 'invalid'
    with pytest.raises(ValueError, match='changed survivor observable kick_x'):
        compact_reference(source, invalid)
    assert not invalid.exists()


def test_frozen_rng_v1():
    # Golden vectors from the unsigned C rng_set in Xtrack v0.118.7.
    expected = np.array([
        [1140625589, 3309989534, 2086142281, 3610630185],
    ], dtype=np.uint32)
    np.testing.assert_array_equal(np.array(storage.frozen_rng_v1(13579, 1)).T, expected)


def test_codec_exactness_and_fallback(tmp_path, monkeypatch):
    monkeypatch.setattr(storage, 'CHUNK_SIZE', 1000)
    n = 2000
    initial = make_initial(n)
    for i, value in enumerate(storage.frozen_rng_v1(13579, n), 1):
        initial[f'initial__rng_s{i}'][:] = value
    initial['initial_px'][:] = np.random.default_rng(2).normal(size=n)
    initial['initial_y'][0] = -0.0  # bitwise equality, not merely numerical
    refs = storage.store_initial(tmp_path, initial, n, rng_seed=13579)
    with ZipFile(tmp_path / storage.BANK_PATH) as bank:
        assert any('.rng-v1.npy' in name for name in bank.namelist())
        assert any('.shuffle-v1.npy' in name for name in bank.namelist())
        assert any('.range-v1.npy' in name for name in bank.namelist())
        assert any('.constant-v1.npy' in name for name in bank.namelist())
    restored = storage.load_initial(tmp_path, {'initial_refs': refs}, input_info(initial, n))
    for key in initial:
        assert storage.same_bytes(restored[key], initial[key])
    # Deliberately change one RNG word. Its chunk must not use the frozen codec.
    initial['initial__rng_s1'][0] ^= np.uint32(1)
    refs = storage.store_initial(tmp_path, initial, n, rng_seed=13579)
    key = json.loads(refs.item())['initial__rng_s1'][0]
    with ZipFile(tmp_path / storage.BANK_PATH) as bank:
        assert key + '.rng-v1.npy' not in bank.namelist()
    restored = storage.load_initial(tmp_path, {'initial_refs': refs}, input_info(initial, n))
    assert storage.same_bytes(restored['initial__rng_s1'], initial['initial__rng_s1'])


def test_legacy_bank_readable(tmp_path, monkeypatch):
    monkeypatch.setattr(storage, 'CHUNK_SIZE', 4)
    initial = make_initial(8)
    bank_path = tmp_path / storage.BANK_PATH
    bank_path.parent.mkdir()
    refs = {}
    with ZipFile(bank_path, 'w') as bank:
        for name, array in initial.items():
            chunks = [array] if array.ndim == 0 else [array[:4], array[4:]]
            refs[name] = []
            for chunk in chunks:
                key = storage.chunk_key(chunk)
                if key + '.npy' not in bank.namelist():
                    bank.writestr(key + '.npy', storage.npy_bytes(chunk))
                refs[name].append(key)
    restored = storage.load_initial(tmp_path, {'initial_refs': np.array(json.dumps(refs))},
                                    input_info(initial, 8))
    assert initial_digest(restored, 8) == initial_digest(initial, 8)


def test_repack_v5(tmp_path):
    from everest_compare_physics import compact_reference, compare, load_manifest
    source = tmp_path / 'old'
    source.mkdir()
    n = 4
    case = 'block-cfc-26gev'
    initial = make_initial(n)
    for i, value in enumerate(storage.frozen_rng_v1(13579, n), 1):
        initial[f'initial__rng_s{i}'][:] = value
    final = storage.compact_final(make_final(initial, [1, -1, 1, -2]), n)
    provenance = dict(sha='a' * 40, python='3.12.0', deps={}, platform={'system': 'test'})
    manifest = dict(workload_version=5, cases=[case], **provenance)
    info = dict(input_info(initial, n), case=case, family='block-cfc',
                energy_gev=26, p0c=26e9, workload_version=5, particle_seed=13579, **provenance)
    events = dict(event_code=np.array([16]), event_name=np.array(['Single Diffractive']),
                  event_n=np.array([2]), event_count_by_particle=np.array([[1, 0, 1, 0]], dtype=np.uint32),
                  event_length_code=np.array([], dtype=np.int64),
                  event_length_by_particle=np.empty((0, n)), deposited_energy=np.array(0.0))
    # Construct an actual legacy raw-chunk bank.
    path = source / storage.BANK_PATH
    path.parent.mkdir()
    refs = {}
    with ZipFile(path, 'w') as bank:
        for key, array in initial.items():
            digest = storage.chunk_key(array)
            if digest + '.npy' not in bank.namelist():
                bank.writestr(digest + '.npy', storage.npy_bytes(array))
            refs[key] = [digest]
    np.savez_compressed(source / f'{case}.npz', **final, **events,
                        initial_refs=np.array(json.dumps(refs)), info=np.array(json.dumps(info)))
    (source / 'reference.json').write_text(json.dumps(manifest))
    output = tmp_path / 'new'
    compact_reference(source, output)
    assert load_manifest(output) == dict(manifest, input_storage_version=2)
    with np.load(output / f'{case}.npz', allow_pickle=False) as new:
        assert json.loads(new['info'].item()) == info
    assert compare(SimpleNamespace(base=source, candidate=output,
                                   fraction_tol=0.01, ks_tol=0.02, map_tol=0.05)) == 0
