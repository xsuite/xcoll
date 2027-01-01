# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import io
import json
import warnings
from pathlib import Path

import pytest
import numpy as np

import xobjects as xo
import xtrack as xt
import xcoll as xc
from xcoll.initial_distribution import generate_delta_from_dispersion


pytestmark = pytest.mark.xcother


@pytest.mark.parametrize('cls', [xc.BlackAbsorber, xc.BlackCrystal])
@pytest.mark.parametrize('legacy,expected', [
    (3.5e-6, (3.5e-6, 3.5e-6)),
    ([3.25e-6], (3.25e-6, 3.25e-6)),
    ([3e-6, 3e-6], (3e-6, 3e-6)),
    ([2e-6, 2.5e-6], (2e-6, 2.5e-6)),
    ([None, 2e-6], (None, 2e-6)),
    (None, (None, None)),
])
def test_legacy_element_emittance(cls, legacy, expected):
    with pytest.warns(FutureWarning, match='emittance'):
        coll = cls(length=0.6, emittance=legacy)
    assert (coll.reference_optics.nemitt_x, coll.reference_optics.nemitt_y) == expected
    # Legacy element dictionaries should still load, but new dictionaries
    # must not contain the deprecated field.
    dct = coll.to_dict()
    assert 'emittance' not in dct
    assert (dct.get('nemitt_x'), dct.get('nemitt_y')) == expected
    legacy_dct = {k: v for k, v in dct.items() if k not in ('nemitt_x', 'nemitt_y')}
    legacy_dct['emittance'] = legacy
    with pytest.warns(FutureWarning, match='emittance'):
        restored = cls.from_dict(legacy_dct)
    assert (restored.reference_optics.nemitt_x, restored.reference_optics.nemitt_y) == expected
    with pytest.warns(FutureWarning, match='emittance'):
        restored.emittance = legacy
    assert (restored.reference_optics.nemitt_x, restored.reference_optics.nemitt_y) == expected
    with pytest.warns(FutureWarning, match='emittance'):
        value = restored.emittance
    if None in expected:
        assert value is None
    elif expected[0] == expected[1]:
        assert value == expected[0]
    else:
        assert value == list(expected)
    with warnings.catch_warnings():
        warnings.simplefilter('error', FutureWarning)
        modern = cls(length=0.6, nemitt_x=expected[0], nemitt_y=expected[1])
        modern = cls.from_dict(modern.to_dict())
    assert (modern.reference_optics.nemitt_x, modern.reference_optics.nemitt_y) == expected


@pytest.mark.parametrize('cls', [xc.BlackAbsorber, xc.BlackCrystal])
def test_conflicting_element_emittance(cls):
    with pytest.warns(FutureWarning, match='emittance'):
        with pytest.raises(ValueError, match='Cannot provide both'):
            cls(length=0.6, emittance=2e-6, nemitt_x=2e-6)


@pytest.fixture
def database_data():
    return json.loads((Path(__file__).parent / 'data/colldb_lhc_run3_b1.json').read_text())


def test_legacy_database_emittance(database_data, tmp_path):
    from ruamel.yaml import YAML

    legacy = dict(database_data)
    ex, ey = legacy.pop('nemitt_x'), legacy.pop('nemitt_y')
    legacy['emittance'] = {'x': ex, 'y': ey}
    with pytest.warns(FutureWarning, match='emittance'):
        db = xc.CollimatorDatabase.from_dict(legacy)
    assert legacy['emittance'] == {'x': ex, 'y': ey}
    assert (db.nemitt_x, db.nemitt_y) == (ex, ey)
    with pytest.warns(FutureWarning, match='emittance'):
        with pytest.raises(ValueError, match='Cannot provide both'):
            xc.CollimatorDatabase.from_dict(dict(legacy, nemitt_x=ex, nemitt_y=ey))
    for suffix, loader, writer in [
        ('json', xc.CollimatorDatabase.from_json, lambda d, f: json.dump(d, f)),
        ('yaml', xc.CollimatorDatabase.from_yaml, lambda d, f: YAML(typ='safe').dump(d, f)),
    ]:
        path = tmp_path / f'legacy.{suffix}'
        with path.open('w') as stream:
            writer(legacy, stream)
        with pytest.warns(FutureWarning, match='emittance'):
            restored = loader(path, nemitt_x=ex, nemitt_y=ey)
        assert (restored.nemitt_x, restored.nemitt_y) == (ex, ey)
        modern = restored.to_dict()
        assert 'emittance' not in modern
        assert (modern['nemitt_x'], modern['nemitt_y']) == (ex, ey)
        with path.open('w') as stream:
            writer(modern, stream)
        with warnings.catch_warnings():
            warnings.simplefilter('error', FutureWarning)
            restored = loader(path)
        assert (restored.nemitt_x, restored.nemitt_y) == (ex, ey)


@pytest.mark.parametrize('cls', [xc.BlackAbsorber, xc.BlackCrystal])
def test_explicit_angle_units(cls):
    rad = cls(length=1, angle_rad=np.pi/4, tilt_rad=1e-3)
    deg = cls(length=1, angle_deg=45, tilt_deg=np.rad2deg(1e-3))
    np.testing.assert_allclose(rad.angle_rad, deg.angle_rad)
    np.testing.assert_allclose(rad.tilt_rad, deg.tilt_rad)
    assert rad.angle_deg == 45
    assert np.isclose(rad.tilt_deg, np.rad2deg(1e-3))
    deg.angle_deg = 90
    assert np.isclose(deg.angle_rad, np.pi/2)
    deg.tilt_deg = 0.1
    assert np.isclose(deg.tilt_rad, np.deg2rad(0.1))
    with pytest.raises(ValueError, match='Use only one'):
        cls(length=1, angle_rad=0, angle_deg=0)
    with pytest.raises(ValueError, match='Use only one'):
        cls(length=1, tilt_rad=0, tilt_deg=0)


@pytest.mark.parametrize('cls', [xc.BlackAbsorber, xc.BlackCrystal])
def test_legacy_angle_and_serialisation(cls):
    with pytest.warns(FutureWarning, match='angle_rad'):
        el = cls(length=1, angle=90)
    with pytest.warns(FutureWarning, match='angle_rad'):
        assert el.angle == 90
    with pytest.warns(FutureWarning, match='angle_rad'):
        el.angle = 45
    with pytest.warns(FutureWarning, match='tilt_rad'):
        el.tilt = 0.001
    with pytest.warns(FutureWarning, match='tilt_rad'):
        assert el.tilt == 0.001
    assert np.isclose(el.angle_rad, np.pi/4)
    dct = json.loads(json.dumps(el.to_dict(), cls=xo.JEncoder))
    assert 'angle_deg' in dct and 'angle' not in dct
    assert dct['angle_deg'] == 45
    assert 'tilt_rad' in dct and 'tilt' not in dct
    assert np.isclose(dct['tilt_rad'], 0.001)
    assert np.isclose(cls.from_dict(dct).angle_rad, np.pi/4)
    dct.pop('angle_deg')
    explicit_rad = {**dct, 'angle_rad': np.pi/4}
    assert np.isclose(cls.from_dict(explicit_rad).angle_rad, np.pi/4)
    dct['angle'] = 45
    dct['tilt'] = dct.pop('tilt_rad')
    with warnings.catch_warnings():
        warnings.simplefilter('error', FutureWarning)
        restored = cls.from_dict(dct)
    assert np.isclose(restored.angle_rad, np.pi/4)
    assert np.isclose(restored.tilt_rad, 0.001)


def test_jaw_angle_units():
    el = xc.BlackAbsorber(length=1, angle_L_deg=45, angle_R_rad=np.pi/3,
                          tilt_L_deg=0.1, tilt_R_rad=0.002)
    np.testing.assert_allclose(el.angle_rad, [np.pi/4, np.pi/3])
    np.testing.assert_allclose(el.angle_deg, [45, 60])
    np.testing.assert_allclose(el.tilt_rad, [np.deg2rad(0.1), 0.002])
    el.angle_L_deg = 30
    assert np.isclose(el.angle_L_rad, np.pi/6)
    el.tilt_R_deg = 0.2
    assert np.isclose(el.tilt_R_rad, np.deg2rad(0.2))
    with pytest.warns(FutureWarning, match='angle_L_rad'):
        el.angle_L = 45
    assert np.isclose(el.angle_L_rad, np.pi/4)
    with pytest.warns(FutureWarning, match='tilt_L_rad'):
        el.tilt_L = 0.002
    with pytest.warns(FutureWarning, match='tilt_R_rad'):
        assert np.isclose(el.tilt_R, np.deg2rad(0.2))
    with pytest.raises(ValueError):
        xc.BlackAbsorber(length=1, angle_deg=30, angle_R_rad=0.4)
    with pytest.raises(ValueError):
        xc.BlackAbsorber(length=1, angle_L_deg=30, angle_L_rad=0.4)


def test_colldb_explicit_units():
    def db(**settings):
        return xc.CollimatorDatabase(collimator_dict={'c': {'gap': 5, **settings}},
                                    nemitt_x=3.5e-6, nemitt_y=3.5e-6)

    old = db(angle=90, tilt=0.001)
    new = db(angle_rad=np.pi/2, tilt_deg=np.rad2deg(0.001))
    assert np.isclose(old['c']['angle'], new['c']['angle'])
    assert np.isclose(old['c']['tilt'], new['c']['tilt'])
    saved = old.to_dict()['collimators']['c']
    assert saved['tilt_rad'] == 0.001 and 'tilt' not in saved
    with pytest.raises(ValueError):
        db(angle=90, angle_rad=np.pi/2)


@pytest.mark.parametrize('angle', [1.0, 45.0, 90.0])
def test_legacy_colldb_serialisation(angle):
    old = {'nemitt_x': 3.5e-6, 'nemitt_y': 3.5e-6,
           'families': {'f': {'gap': 5, 'angle': angle, 'tilt': 0.001}},
           'collimators': {'inherited': {'family': 'f'},
                           'overridden': {'family': 'f', 'angle': 0, 'tilt_rad': 0},
                           'standalone': {'gap': 5, 'angle': angle, 'tilt': 0.002}}}
    with warnings.catch_warnings():
        warnings.simplefilter('error', FutureWarning)
        db = xc.CollimatorDatabase.from_json(io.StringIO(json.dumps(old)))
    assert db['inherited']['angle'] == angle
    assert db['overridden']['angle'] == 0
    saved = db.to_dict()
    assert 'angle' not in saved['families']['f']
    assert np.isclose(saved['families']['f']['angle_deg'], angle)
    assert saved['collimators']['overridden']['angle_deg'] == 0
    assert saved['families']['f']['tilt_rad'] == 0.001
    assert 'tilt' not in saved['families']['f']
    assert saved['collimators']['overridden']['tilt_rad'] == 0
    assert saved['collimators']['standalone']['tilt_rad'] == 0.002
    assert np.isclose(saved['collimators']['standalone']['angle_deg'], angle)
    assert all('angle' not in val for val in saved['collimators'].values())
    assert db['f']['angle'] == angle  # serialising must not mutate the database
    for file_format in ('json', 'yaml'):
        buffer = io.StringIO()
        getattr(db, 'to_' + file_format)(buffer)
        buffer.seek(0)
        restored = getattr(xc.CollimatorDatabase, 'from_' + file_format)(buffer)
        for name in ('inherited', 'overridden', 'standalone'):
            assert np.isclose(restored[name]['angle'], db[name]['angle'], rtol=0, atol=1e-12)
            assert np.isclose(restored[name]['tilt'], db[name]['tilt'], rtol=0, atol=1e-12)


def test_colldb_mixed_unit_family_override(tmp_path):
    old_yaml = """
    nemitt_x: 3.5e-6
    nemitt_y: 3.5e-6
    families:
      - &F {gap: 5, angle: 90, tilt: 0.001}
    collimators:
      inherited: {<<: *F}
      overridden: {<<: *F, angle_rad: 0, tilt_rad: 0}
    """
    path = tmp_path / 'old.yaml'
    path.write_text(old_yaml)
    db = xc.CollimatorDatabase.from_yaml(path)
    assert db['inherited']['angle'] == 90
    assert db['overridden']['angle'] == 0
    assert db.to_dict()['collimators']['overridden']['angle_deg'] == 0
    assert db['inherited']['tilt'] == 0.001
    assert db['overridden']['tilt'] == 0
    assert db.to_dict()['collimators']['overridden']['tilt_rad'] == 0


def test_legacy_serialised_jaw_angles():
    with warnings.catch_warnings():
        warnings.simplefilter('error', FutureWarning)
        el = xc.BlackAbsorber.from_dict({'length': 1, 'angle_L': 1, 'angle_R': 45})
    np.testing.assert_allclose(el.angle_rad, np.deg2rad([1, 45]))
    assert 'angle_deg' in el.to_dict() and 'angle' not in el.to_dict()
    np.testing.assert_allclose(el.to_dict()['angle_deg'], [1, 45])
    with pytest.raises(ValueError, match='Conflicting angular units'):
        xc.BlackAbsorber.from_dict({'length': 1, 'angle': 90, 'angle_rad': 0})


@pytest.mark.parametrize('cls', [xc.BlackAbsorber, xc.BlackCrystal])
def test_legacy_tilt_constructor(cls):
    with pytest.warns(FutureWarning, match='tilt_rad'):
        el = cls(length=1, tilt=0.001)
    assert np.isclose(el.tilt_rad, 0.001)

@pytest.mark.parametrize('cls', [xc.BlackAbsorber, xc.BlackCrystal])
def test_collimator_geometric_optics(cls):
    line = xt.Line(elements={'coll': cls(length=0.1), 'drift': xt.Drift(length=1.)},
                   particle_ref=xt.Particles(p0c=2e9))
    coll = line.get('coll')
    bg = line.particle_ref.beta0[0] * line.particle_ref.gamma0[0]
    tt = line.get_table()
    tw = xt.Table(dict(name=tt.name, s=tt.s, betx=np.full(3, 10.), bety=np.full(3, 12.),
                       alfx=np.zeros(3), alfy=np.zeros(3), x=np.zeros(3), y=np.zeros(3)))
    norm = dict(nemitt_x=2e-6, nemitt_y=3e-6)
    geom = dict(gemitt_x=2e-6/bg, gemitt_y=3e-6/bg)
    line.xcoll.collimators.assign_optics(twiss=tw, **norm)
    coll.gap = 5
    jaw = coll.jaw
    line.xcoll.collimators.assign_optics(twiss=tw, **geom)
    np.testing.assert_allclose(coll.jaw, jaw)
    assert coll.reference_optics.nemitt_x == pytest.approx(2e-6)
    coll.assign_optics(reference_optics=coll.reference_optics,
                       gemitt_x=4e-6/bg, nemitt_y=3e-6)
    assert coll.reference_optics.nemitt_x == pytest.approx(4e-6)
    with pytest.raises(ValueError, match='Cannot provide both'):
        coll.assign_optics(reference_optics=coll.reference_optics, **norm, **geom)
    line.xcoll.collimators.set_reference_emittance(**geom)
    np.testing.assert_allclose(coll.jaw, jaw)
    coll.set_reference_emittance(gemitt_x=4e-6/bg)
    assert coll.reference_optics.nemitt_x == pytest.approx(4e-6)
    coll.set_reference_emittance(gemitt_x=None)
    assert coll.reference_optics.nemitt_x is None


def test_database_geometric_emittances():
    data = json.loads((Path(__file__).parent / 'data/colldb_lhc_run3_b1.json').read_text())
    ex, ey = data['nemitt_x'], data['nemitt_y']
    bg = 2.3
    original = xc.CollimatorDatabase.from_dict(data)
    geometric = xc.CollimatorDatabase.from_dict(data, gemitt_x=ex/bg,
                                                gemitt_y=ey/bg, beta_gamma_rel=bg)
    assert geometric.nemitt_x == pytest.approx(original.nemitt_x)
    assert geometric.nemitt_y == pytest.approx(original.nemitt_y)
    without_emittance = {k: v for k, v in data.items() if k not in ('nemitt_x', 'nemitt_y')}
    mixed = xc.CollimatorDatabase.from_dict(without_emittance, gemitt_x=ex/bg,
                                            nemitt_y=ey, beta_gamma_rel=bg)
    assert mixed.nemitt_x == pytest.approx(ex)
    with pytest.raises(ValueError, match='beta_gamma_rel'):
        xc.CollimatorDatabase.from_dict(data, gemitt_x=ex/bg, gemitt_y=ey/bg)
    with pytest.raises(ValueError, match='Cannot provide both'):
        xc.CollimatorDatabase.from_dict(data, nemitt_x=ex, gemitt_x=ex/bg,
                                        nemitt_y=ey, beta_gamma_rel=bg)


def test_blowup_geometric_emittance():
    blowup = xc.BlowUp(plane='H')
    blowup.name = 'blowup'
    blowup.line = None
    tw = xt.Table(dict(name=np.array(['blowup']), gamx=np.array([0.1])))
    blowup.calibrate_by_emittance(2e-6, beta_gamma_rel=2.3, twiss=tw)
    expected = blowup.calibration
    blowup.calibrate_by_emittance(gemitt=2e-6/2.3, twiss=tw)
    assert blowup.calibration == pytest.approx(expected)
    with pytest.raises(ValueError, match='Cannot provide both'):
        blowup.calibrate_by_emittance(2e-6, gemitt=1e-6, twiss=tw)


def test_delta_geometric_emittances():
    line = xt.Line(elements={'coll': xt.Drift(length=0.1), 'rest': xt.Drift(length=1.)},
                   particle_ref=xt.Particles(p0c=2e9))
    line.build_tracker()
    tw = line.twiss4d(betx=3, bety=5, dx=0.5)
    bg = line.particle_ref.beta0[0] * line.particle_ref.gamma0[0]
    kwargs = dict(line=line, at_element='coll', plane='x', position_mm=0.002,
                  betatron_cut=2., twiss=tw)
    dn = generate_delta_from_dispersion(**kwargs, nemitt_x=2e-6, nemitt_y=3e-6)
    dg = generate_delta_from_dispersion(**kwargs, gemitt_x=2e-6/bg, gemitt_y=3e-6/bg)
    np.testing.assert_allclose(dn, dg, rtol=1e-13)


@pytest.fixture
def optics_line():
    line = xt.Line(elements={'a': xc.BlackAbsorber(length=0.1),
                             'b': xc.BlackCrystal(length=0.2),
                             'pending': xc.BlackAbsorber(length=0.3),
                             'drift': xt.Drift(length=1.)},
                   particle_ref=xt.Particles(p0c=2e9))
    tt = line.get_table()
    n = len(tt)
    tw = xt.Table(dict(name=tt.name, s=tt.s, betx=np.full(n, 10.),
                       bety=np.full(n, 12.), alfx=np.zeros(n), alfy=np.zeros(n),
                       x=np.zeros(n), y=np.zeros(n)))
    for name, bg in [('a', 2.), ('b', 100.)]:
        line.get(name).assign_optics(name=name, twiss=tw, beta_gamma_rel=bg,
                                    nemitt_x=2e-6, nemitt_y=3e-6)
    return line, tw


def test_heterogeneous_reference_energy(optics_line):
    line, _ = optics_line
    api = line.xcoll.collimators
    a, b, pending = (line.get(name) for name in ('a', 'b', 'pending'))
    # All conversions must succeed before any metadata is changed.
    with pytest.raises(ValueError, match='beta_gamma_rel'):
        api.set_reference_emittance(names=['a', 'b', 'pending'], gemitt_x=1e-9)
    assert a.reference_optics.nemitt_x == b.reference_optics.nemitt_x == 2e-6
    assert pending.reference_optics.nemitt_x is None
    api.set_reference_emittance(names=['a', 'b'], gemitt_x=1e-9, nemitt_y=4e-6)
    assert a.reference_optics.nemitt_x == pytest.approx(2e-9)
    assert b.reference_optics.nemitt_x == pytest.approx(100e-9)
    assert a.reference_optics.nemitt_y == b.reference_optics.nemitt_y == 4e-6
    api.set_reference_emittance(names=['a', 'b'], gemitt_x=2e-9)
    assert a.reference_optics.nemitt_y == b.reference_optics.nemitt_y == 4e-6
    # Exercise a heterogeneous combined table too.
    ref = api.reference_optics
    api.assign_optics(reference_optics=ref, gemitt_x=3e-9)
    assert a.reference_optics.nemitt_x == pytest.approx(6e-9)
    assert b.reference_optics.nemitt_x == pytest.approx(300e-9)
    assert a.reference_optics.nemitt_y == b.reference_optics.nemitt_y == 4e-6


def test_clearing_pending_emittance(optics_line):
    line, _ = optics_line
    coll = line.get('pending')
    coll.set_reference_emittance(nemitt_x=2e-6, nemitt_y=3e-6)
    assert coll.reference_optics.beta_gamma_rel is None
    coll.set_reference_emittance(gemitt_x=None)
    assert coll.reference_optics.nemitt_x is None
    assert coll.reference_optics.nemitt_y == 3e-6
    line.xcoll.collimators.set_reference_emittance(names='pending', gemitt_y=None)
    assert coll.reference_optics.nemitt_y is None
    with pytest.raises(ValueError, match='Cannot provide both'):
        coll.set_reference_emittance(nemitt_x=None, gemitt_x=None)
    with pytest.raises(ValueError, match='Cannot provide both'):
        line.xcoll.collimators.set_reference_emittance(nemitt_y=None, gemitt_y=None)


def test_normalised_fast_path(optics_line, monkeypatch):
    from xcoll.beam_elements import base
    from xcoll import line_tools

    def unexpected(*args, **kwargs):
        pytest.fail('Normalised-only API invoked geometric conversion')

    monkeypatch.setattr(base, '_normalized_emittance', unexpected)
    monkeypatch.setattr(line_tools, '_normalized_emittance', unexpected)
    line, tw = optics_line
    api = line.xcoll.collimators
    api.assign_optics(names=['a', 'b'], twiss=tw, nemitt_x=2e-6, nemitt_y=3e-6)
    api.set_reference_emittance(names=['a', 'b'], nemitt_x=4e-6)
    api.set_reference_emittance(names='pending', gemitt_y=None)
    for name in ['a', 'b']:
        assert line.get(name).reference_optics.nemitt_x == 4e-6


def test_reference_energy_reassignment(optics_line):
    line, tw = optics_line
    coll = line.get('a')
    coll.assign_optics(name='a', twiss=tw, beta_gamma_rel=2.,
                       gemitt_x=1e-6, gemitt_y=2e-6)
    coll.assign_optics(name='a', twiss=tw, beta_gamma_rel=10.)
    assert coll.reference_optics.nemitt_x == pytest.approx(2e-6)
    assert coll.reference_optics.nemitt_y == pytest.approx(4e-6)
    assert coll.reference_optics.gemitt_x == pytest.approx(2e-7)
    assert coll.reference_optics.gemitt_y == pytest.approx(4e-7)


@pytest.mark.parametrize('bad', [0., -1., np.nan, np.inf, -np.inf])
def test_invalid_reference_emittance(optics_line, bad):
    line, _ = optics_line
    coll = line.get('a')
    with pytest.raises(ValueError, match='gemitt_x'):
        coll.set_reference_emittance(gemitt_x=bad)
    with pytest.raises(ValueError, match='nemitt_y'):
        coll.set_reference_emittance(nemitt_y=bad)
    assert coll.reference_optics.nemitt_x == 2e-6
    assert coll.reference_optics.nemitt_y == 3e-6


@pytest.fixture
def database_data():
    return json.loads((Path(__file__).parent / 'data/colldb_lhc_run3_b1.json').read_text())


def test_database_constructor_and_roundtrip(database_data, tmp_path):
    data = database_data
    ex, ey = data['nemitt_x'], data['nemitt_y']
    db = xc.CollimatorDatabase(collimator_dict=data['Collimators'],
                               family_dict=data.get('families', {}),
                               gemitt_x=ex/2.3, nemitt_y=ey, beta_gamma_rel=2.3)
    assert db.nemitt_x == pytest.approx(ex)
    assert db.nemitt_y == pytest.approx(ey)
    # A JSON mapping is also valid YAML, but use a genuine YAML serialisation.
    from ruamel.yaml import YAML
    for suffix, loader in [('json', xc.CollimatorDatabase.from_json),
                           ('yaml', xc.CollimatorDatabase.from_yaml)]:
        path = tmp_path / f'db.{suffix}'
        if suffix == 'json':
            path.write_text(json.dumps(db.to_dict()))
        else:
            with path.open('w') as stream:
                YAML(typ='safe').dump(db.to_dict(), stream)
        restored = loader(path, gemitt_x=ex/2.3, nemitt_y=ey, beta_gamma_rel=2.3)
        assert restored.nemitt_x == pytest.approx(ex)
        assert restored.nemitt_y == pytest.approx(ey)
        restored = loader(path)
        assert restored.nemitt_x == pytest.approx(ex)
        assert restored.nemitt_y == pytest.approx(ey)


@pytest.mark.parametrize('bad', [None, 0., -1., np.nan, np.inf])
def test_invalid_database_emittance(database_data, bad):
    data = database_data
    ey = data['nemitt_y']
    data['nemitt_x'] = bad
    with pytest.raises(ValueError, match='nemitt_x'):
        xc.CollimatorDatabase.from_dict(data)
    with pytest.raises(ValueError, match='nemitt_x'):
        xc.CollimatorDatabase(collimator_dict=data['Collimators'],
                              family_dict=data.get('families', {}), nemitt_x=bad, nemitt_y=ey)


@pytest.mark.parametrize('bad_bg', [None, 0., -1., np.nan, np.inf])
def test_invalid_database_reference_energy(database_data, bad_bg):
    with pytest.raises(ValueError, match='beta_gamma_rel'):
        xc.CollimatorDatabase.from_dict(database_data, gemitt_x=1e-6, gemitt_y=1e-6,
                                       beta_gamma_rel=bad_bg)


@pytest.mark.parametrize('plane', ['H', 'V'])
def test_blowup_without_line(plane):
    blowup = xc.BlowUp(plane=plane)
    blowup.name = 'blowup'
    tw = xt.Table(dict(name=np.array(['blowup']), gamx=np.array([0.1]), gamy=np.array([0.2])))
    blowup.calibrate_by_emittance(gemitt=1e-6, twiss=tw)
    expected = np.sqrt(3 * (0.1 if plane == 'H' else 0.2) * 1e-6 * 0.05)
    assert blowup.calibration == pytest.approx(expected)
    blowup.calibrate_by_emittance(2e-6, beta_gamma_rel=2., twiss=tw)
    assert blowup.calibration == pytest.approx(expected)
    for bad in [0., -1., np.nan, np.inf]:
        with pytest.raises(ValueError, match='gemitt'):
            blowup.calibrate_by_emittance(gemitt=bad, twiss=tw)
        with pytest.raises(ValueError, match='nemitt'):
            blowup.calibrate_by_emittance(nemitt=bad, beta_gamma_rel=2., twiss=tw)
        with pytest.raises(ValueError, match='beta_gamma_rel'):
            blowup.calibrate_by_emittance(nemitt=2e-6, beta_gamma_rel=bad, twiss=tw)
        assert blowup.calibration == pytest.approx(expected)
    with pytest.raises(ValueError, match='beta_gamma_rel'):
        blowup.calibrate_by_emittance(nemitt=2e-6, twiss=tw)


@pytest.mark.parametrize('emittances, match', [({}, 'nemitt_x'),
    ({'nemitt_x': 1e-6}, 'nemitt_y'),
    ({'nemitt_y': 1e-6}, 'nemitt_x'),
    ({'nemitt_x': 1e-6, 'gemitt_x': 1e-6, 'nemitt_y': 1e-6}, 'Cannot provide both'),
    ({'nemitt_x': 1e-6, 'gemitt_y': np.nan}, 'gemitt_y')])
def test_delta_invalid_emittances(emittances, match):
    # Input validation should precede tracker/Twiss access.
    with pytest.raises(ValueError, match=match):
        generate_delta_from_dispersion(None, 'coll', plane='x', position_mm=0.002,
                                       **emittances)


@pytest.mark.parametrize('p0c', [2e9, 7e12])
@pytest.mark.parametrize('plane', ['x', 'y'])
@pytest.mark.parametrize('match_at_front', [True, False])
def test_delta_face_and_coupling(p0c, plane, match_at_front):
    line = xt.Line(elements={'coll': xt.Drift(length=0.1), 'rest': xt.Drift(length=1.)},
                   particle_ref=xt.Particles(p0c=p0c))
    line.build_tracker()
    tw = line.twiss4d(betx=3., bety=5., dx=0.5, dy=0.3, dpx=0.1, dpy=-0.2)
    # Supply deliberately coupled optics and different face orbits/dispersion.
    # Rotate both transverse canonical pairs, preserving symplecticity.
    angle = 0.35
    c, s = np.cos(angle), np.sin(angle)
    rot = np.eye(6)
    rot[:4, :4] = [[c, 0., s, 0.], [0., c, 0., s],
                   [-s, 0., c, 0.], [0., -s, 0., c]]
    tw.W_matrix[:] = rot @ tw.W_matrix
    tw.x[:2] = [1e-4, 2e-4]
    tw.y[:2] = [-1e-4, -2e-4]
    tw.dx[:2] = [0.5, 0.6]
    tw.dy[:2] = [0.3, 0.2]
    bg = line.particle_ref.beta0[0] * line.particle_ref.gamma0[0]
    ex, ey = 2e-6/bg, 3e-6/bg
    row = 0 if match_at_front else 1
    coord = 0 if plane == 'x' else 2
    w = tw.W_matrix[row, coord]
    sigma = np.sqrt(ex * np.sum(w[:2]**2) + ey * np.sum(w[2:4]**2))
    position, cut = 0.002, 2.
    expected = (position - cut*sigma - tw[plane][row]) / tw['d'+plane][row]
    kwargs = dict(line=line, at_element='coll', plane=plane, position_mm=position,
                  betatron_cut=cut, twiss=tw, match_at_front=match_at_front)
    for emittances in (dict(nemitt_x=2e-6, nemitt_y=3e-6),
                       dict(gemitt_x=ex, gemitt_y=ey),
                       dict(nemitt_x=2e-6, gemitt_y=ey)):
        assert generate_delta_from_dispersion(**kwargs, **emittances) == pytest.approx(
            expected, rel=1e-12, abs=1e-15)
