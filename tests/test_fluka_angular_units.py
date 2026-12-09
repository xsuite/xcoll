# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import json
from math import pi

import pytest

import xcoll as xc
from xcoll.scattering_routines.fluka.environment import FlukaInterface


@pytest.mark.parametrize('cls', [xc.FlukaPrototype, xc.FlukaAssembly])
def test_fluka_explicit_angle_units(cls, monkeypatch):
    monkeypatch.setattr(xc.FlukaPrototype, '_registry', [])
    rad = cls(fedb_series='test', fedb_tag='rad', angle_rad=pi/2)
    deg = cls(fedb_series='test', fedb_tag='deg', angle_deg=90)
    assert rad.angle_rad == pytest.approx(pi/2)
    assert deg.angle_rad == pytest.approx(pi/2)
    assert rad.angle_deg == pytest.approx(90)
    assert deg.angle_deg == pytest.approx(90)
    assert xc.FlukaPrototype().angle_rad is None
    assert xc.FlukaAssembly().angle_deg is None
    dct = rad.to_dict()
    assert dct['angle_deg'] == pytest.approx(90)
    assert 'angle' not in dct and 'angle_rad' not in dct
    assert cls.from_dict(dct).angle_rad == pytest.approx(pi/2)
    assert cls.from_dict({**dct, 'angle_deg': 45}).angle_rad == pytest.approx(pi/4)
    rad_dct = {key: val for key, val in dct.items() if key != 'angle_deg'}
    assert cls.from_dict({**rad_dct, 'angle_rad': pi/2}).angle_deg == pytest.approx(90)
    with pytest.raises(ValueError, match='Obsolete FLUKA'):
        cls.from_dict({**rad_dct, 'angle': pi/2})
    with pytest.raises(ValueError, match='Use only one'):
        cls.from_dict({**dct, 'angle_rad': pi/2})
    with pytest.warns(FutureWarning, match='angle_rad'):
        old = cls(fedb_series='test', fedb_tag='old', angle=pi/2)
    with pytest.warns(FutureWarning, match='angle_rad'):
        assert old.angle == pytest.approx(pi/2)
    assert old.angle_deg == pytest.approx(90)


def test_obsolete_fedb_metadata_requires_reimport(tmp_path):
    class MockInterface:
        fedb = tmp_path / 'fedb'
        _check_fedb_metadata = FlukaInterface._check_fedb_metadata
        _init_fedb = FlukaInterface._init_fedb

    interface = MockInterface()
    metadata = interface.fedb / 'metadata'
    metadata.mkdir(parents=True)
    path = metadata / 'test_assembly.lbp.json'
    old = {'__class__': 'FlukaAssembly', 'angle': pi/2}
    path.write_text(json.dumps(old))
    with pytest.raises(RuntimeError, match='reimport the original FEDB') as exc:
        interface._init_fedb(overwrite=True)
    assert str(interface.fedb) in str(exc.value)
    assert path.name in str(exc.value)
    assert json.loads(path.read_text()) == old
    assert list(interface.fedb.iterdir()) == [metadata]
    path.write_text(json.dumps({'__class__': 'FlukaAssembly', 'angle_deg': 90}))
    interface._check_fedb_metadata()
