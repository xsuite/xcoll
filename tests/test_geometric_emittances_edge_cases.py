import json
from pathlib import Path

import numpy as np
import pytest
import xtrack as xt
import xcoll as xc

from xcoll.initial_distribution import generate_delta_from_dispersion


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
    ex, ey = data['emittance']['x'], data['emittance']['y']
    db = xc.CollimatorDatabase(collimator_dict=data['collimators'],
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
    ey = data['emittance']['y']
    data['emittance']['x'] = bad
    with pytest.raises(ValueError, match='nemitt_x'):
        xc.CollimatorDatabase.from_dict(data)
    with pytest.raises(ValueError, match='nemitt_x'):
        xc.CollimatorDatabase(collimator_dict=data['collimators'],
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
