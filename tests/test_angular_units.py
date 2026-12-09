# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import io
import json
import warnings

import numpy as np
import pytest

import xcoll as xc
import xobjects as xo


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
