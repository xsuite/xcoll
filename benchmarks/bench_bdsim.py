"""BDSIM engine benchmark matrix: collimators, a Si crystal, ions, and start-up.

The collimator cases are the same as in bench_geant4.py (except the tip, which has
no BDSIM equivalent), such that the Geant4 and BDSIM engines can be compared.

The BDSIM physics list is global, and a crystal switches it to channelling, so the
collimator, crystal, and ion cases each get their own engine start (with rpyc
re-entry protection, the default). Engine start-up is not timed in the tracking
benchmarks, but has a benchmark of its own.
"""
import numpy as np
import pytest
import xpart as xp
import xtrack as xt
import xcoll as xc

try:
    from .perf.particle_metrics import count_lost_primaries
except ImportError:
    from perf.particle_metrics import count_lost_primaries

N = 500
N_ION = 200
SEED = 20261110
ENGINE_SEED = 1993
ROUNDS = 3
BENDING_ANGLE = 149e-6

COLLIMATOR_CASES = ['titanium-hit', 'titanium-miss', 'titanium-grazing',
                    'tungsten-hit', 'beryllium-hit', 'copper-hit']
CRYSTAL_CASES = ['silicon-crystal-hit', 'silicon-crystal-miss']
# Pb ions right at the jaw edge, as at a primary collimator: part of them fragment
# close to the surface and the fragments come out (deeper, nothing survives 0.6 m)
ION_CASES = ['pb208-carbon-edge']

_MATERIALS = {'titanium': xc.materials.Titanium, 'tungsten': xc.materials.Tungsten,
              'beryllium': xc.materials.Beryllium, 'copper': xc.materials.Copper,
              'carbon': xc.materials.CarbonFibreComposite}


def _group(case):
    if case in CRYSTAL_CASES:
        return 'crystal'
    if case in ION_CASES:
        return 'ion'
    return 'collimator'


def _reference(group):
    if group == 'ion':
        return xt.Particles('Pb208', p0c=6.8e12*82, q0=82)
    return xt.Particles('proton', p0c=6.8e12)


def _make_case(name):
    if name in CRYSTAL_CASES:
        return xc.BdsimCrystal(length=0.004, material=xc.materials.Silicon, side='+',
                               jaw=0.001, bending_angle=BENDING_ANGLE)
    return xc.BdsimCollimator(length=0.6, jaw=0.001, material=_MATERIALS[_material(name)])


def _material(name):
    # Ion cases are named <ion>-<material>-<impact>
    return name.split('-')[1] if name in ION_CASES else name.split('-')[0]


def _particles(name, reference):
    num = N_ION if name in ION_CASES else N
    rng = np.random.default_rng(SEED)
    if name.endswith('miss'):
        x = rng.normal(0.0, 5e-5, num)
    elif name.endswith('grazing'):
        x = rng.normal(0.001, 2e-6, num)
    elif name.endswith('edge'):
        x = rng.normal(0.001, 2e-7, num)
    else:
        x = rng.normal(0.0011, 1e-5, num)
    # Ions need much more room for fragments
    capacity = num*400 if name in ION_CASES else num*4
    return xp.build_particles(x=x, px=rng.normal(0, 3e-6, num),
                              y=rng.normal(0, 1e-4, num), py=rng.normal(0, 3e-6, num),
                              particle_ref=reference, _capacity=capacity)


def _check_ready():
    try:
        ready = xc.bdsim.interface.ready and xc.bdsim.interface.compiled
    except (ImportError, OSError, RuntimeError, ValueError) as exc:
        pytest.skip(f'BDSIM environment unavailable: {exc}')
    if not ready:
        pytest.skip('BDSIM environment not ready (missing binaries or python bindings)')
    try:
        import rpyc  # noqa: F401
    except ImportError:
        pytest.skip('rpyc is needed for the BDSIM engine with re-entry protection')
    # A link that is too old is an error, not a skip: it would silently stop the history
    xc.bdsim.interface.assert_link_api_version()


@pytest.fixture(scope='module')
def bdsim_cases():
    """Lazily start BDSIM once per group of cases (collimator, crystal, ion)."""
    _check_ready()
    engine = xc.bdsim.engine
    if engine.is_running():
        engine.stop(clean=True)
    state = {'group': None, 'elements': {}, 'initial': {}}

    def get_case(case):
        group = _group(case)
        if state['group'] != group:
            if engine.is_running():
                engine.stop(clean=True)
            state.update(group=None, elements={}, initial={})
            names = {'collimator': COLLIMATOR_CASES, 'ion': ION_CASES,
                     # Both impact distributions use one physical crystal
                     'crystal': CRYSTAL_CASES[:1]}[group]
            elements = {name: _make_case(name) for name in names}
            reference = _reference(group)
            cases = CRYSTAL_CASES if group == 'crystal' else names
            initial = {name: _particles(name, reference) for name in cases}
            engine.start(elements=list(elements.values()), particle_ref=reference,
                         seed=ENGINE_SEED)
            state.update(group=group, elements=elements, initial=initial)
        key = CRYSTAL_CASES[0] if group == 'crystal' else case
        return state['elements'][key], state['initial'][case]

    try:
        yield get_case
    finally:
        if engine.is_running():
            engine.stop(clean=True)


def _track(benchmark, coll, p0):
    coll.track(p0.copy())  # warm-up outside timing

    def setup():
        return (p0.copy(),), {}

    def track(p):
        coll.track(p)
        return p

    return benchmark.pedantic(track, setup=setup, rounds=ROUNDS, warmup_rounds=0)


def _info(case, num, lost, geometry, material):
    return dict(protocol=1, particles=num, engine='bdsim', physics_case=case,
                material=material, geometry=geometry, coordinate_seed=SEED,
                particle_seed=ENGINE_SEED, lost_fraction=lost/num)


@pytest.mark.bdsim
@pytest.mark.benchmark(group='BDSIM | tracking')
@pytest.mark.parametrize('case', COLLIMATOR_CASES, ids=COLLIMATOR_CASES)
def bench_bdsim_tracking(benchmark, bdsim_cases, case):
    coll, p0 = bdsim_cases(case)
    result = _track(benchmark, coll, p0)
    lost = count_lost_primaries(result, N)
    if case.endswith('miss'):
        assert lost == 0
    benchmark.extra_info.update(_info(case, N, lost, 'collimator', _material(case)))


@pytest.mark.bdsim
@pytest.mark.benchmark(group='BDSIM | crystal')
@pytest.mark.parametrize('case', CRYSTAL_CASES, ids=CRYSTAL_CASES)
def bench_bdsim_crystal(benchmark, bdsim_cases, case):
    crystal, p0 = bdsim_cases(case)
    result = _track(benchmark, crystal, p0)
    lost = count_lost_primaries(result, N)
    if case.endswith('miss'):
        assert lost == 0
    info = _info(case, N, lost, 'crystal', 'silicon')
    # Fraction of the surviving primaries deflected by more than half the bending angle
    ids = np.asarray(result.particle_id)
    valid = (np.asarray(result.state) > 0) & (ids >= 0) & (ids < N)
    kick = np.asarray(result.px)[valid] - np.asarray(p0.px)[ids[valid]]
    if case.endswith('hit'):
        info['channeling_proxy_fraction_of_survivors'] = (
            float(np.mean(kick > 0.5*BENDING_ANGLE)) if kick.size else None)
    benchmark.extra_info.update(info)


@pytest.mark.bdsim
@pytest.mark.benchmark(group='BDSIM | ions')
@pytest.mark.parametrize('case', ION_CASES, ids=ION_CASES)
def bench_bdsim_ions(benchmark, bdsim_cases, case):
    coll, p0 = bdsim_cases(case)
    result = _track(benchmark, coll, p0)
    lost = count_lost_primaries(result, N_ION)
    info = _info(case, N_ION, lost, 'collimator', _material(case))
    ids = np.asarray(result.particle_id)
    # Fragments (and other secondaries) returned and still alive, per incoming ion
    info['returned_secondaries_per_particle'] = float(
        np.count_nonzero((ids >= N_ION) & (np.asarray(result.state) > 0)) / N_ION)
    benchmark.extra_info.update(info)


@pytest.mark.bdsim
@pytest.mark.benchmark(group='BDSIM | start-up')
def bench_bdsim_startup(benchmark):
    """Engine start: launching the rpyc server, and initialising BDSIM and Geant4
    with the collimator cases. Restarted for every round (stop is not timed)."""
    _check_ready()
    engine = xc.bdsim.engine
    if engine.is_running():
        engine.stop(clean=True)
    elements = [_make_case(name) for name in COLLIMATOR_CASES]
    reference = _reference('collimator')

    def setup():
        if engine.is_running():
            engine.stop(clean=True)
        return (), {}

    def start():
        engine.start(elements=elements, particle_ref=reference, seed=ENGINE_SEED)

    try:
        benchmark.pedantic(start, setup=setup, rounds=ROUNDS, warmup_rounds=0)
        assert engine.is_running()
    finally:
        if engine.is_running():
            engine.stop(clean=True)
    benchmark.extra_info.update(protocol=1, engine='bdsim', physics_case='startup',
                                geometry='collimator', num_collimators=len(elements))
