# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import json
from math import pi

import pytest

import xcoll as xc
from xcoll.scattering_routines.fluka import environment
from xcoll.scattering_routines.fluka.environment import FlukaInterface
from xcoll.xaux import FsPath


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


@pytest.fixture
def fedb_interface(tmp_path, monkeypatch):
    class MockInterface:
        fedb = FsPath(tmp_path / 'fedb')
        _find_obsolete_fedb_metadata = FlukaInterface._find_obsolete_fedb_metadata
        _assert_fedb_metadata_current = FlukaInterface._assert_fedb_metadata_current
        _init_fedb = FlukaInterface._init_fedb
        import_fedb = FlukaInterface.import_fedb

    interface = MockInterface()
    template = FsPath(tmp_path / 'template')
    for directory in ('assemblies', 'materials', 'stepsizes', 'metadata/coupling', 'prototypes'):
        (template / directory).mkdir(parents=True)
    (template / 'materials' / 'materials.inp').write_text('bundled materials')
    monkeypatch.setattr(environment, '_FEDB_TEMPLATE', template)
    monkeypatch.setattr(xc.FlukaPrototype, '_registry', [])
    monkeypatch.setattr(xc.fluka, '_interface', interface)
    monkeypatch.setattr(xc.fluka, '_engine', None)
    return interface, template


def _write_metadata(directory, filename, *, series, tag, cls='FlukaAssembly', **angle):
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / filename
    path.write_text(json.dumps({'__class__': cls, 'fedb_series': series,
                               'fedb_tag': tag, **angle}))
    return path


def test_bundled_fedb_metadata_updates_automatically(fedb_interface):
    interface, template = fedb_interface
    filename = 'test_bundled.lbp.json'
    current = _write_metadata(template / 'metadata', filename,
                              series='test', tag='bundled', angle_deg=90)
    installed = _write_metadata(interface.fedb / 'metadata', filename,
                                series='test', tag='bundled', angle=pi/2)
    interface._init_fedb()
    assert installed.read_bytes() == current.read_bytes()
    assert not interface._obsolete_fedb_metadata
    assert xc.fluka.assemblies['test_bundled'].angle_rad == pytest.approx(pi/2)
    # Initialising again is harmless.
    interface._init_fedb()
    assert installed.read_bytes() == current.read_bytes()


def test_obsolete_fedb_metadata_requires_reimport(fedb_interface, tmp_path):
    interface, template = fedb_interface
    source = FsPath(tmp_path / 'external')
    for directory in ('assemblies', 'prototypes', 'materials'):
        (source / directory).mkdir(parents=True)
        (interface.fedb / directory).mkdir(parents=True)
    (source / 'materials' / 'materials.inp').write_text('external materials')
    for directory, filename, cls, tag in (
            ('assemblies', 'test_assembly.lbp', 'FlukaAssembly', 'assembly'),
            ('prototypes', 'test_prototype.inp', 'FlukaPrototype', 'prototype')):
        (source / directory / filename).write_text('new geometry')
        (interface.fedb / directory / filename).write_text('old geometry')
        _write_metadata(template / 'metadata' / 'coupling', filename + '.json',
                        series='test', tag=tag, cls=cls, angle_deg=90)
        _write_metadata(interface.fedb / 'metadata', filename + '.json',
                        series='test', tag=tag, cls=cls, angle=pi/2)
    interface._init_fedb()
    assert xc.fluka.interface is interface  # Recovery must remain accessible.
    assert not xc.FlukaPrototype._registry
    for attr in ('assemblies', 'prototypes', 'engine'):
        with pytest.raises(RuntimeError, match='reimport the original FEDB') as exc:
            getattr(xc.fluka, attr)
        assert str(interface.fedb) in str(exc.value)
        assert 'test_assembly.lbp.json' in str(exc.value)
    # Reimport replaces obsolete entries even with the default overwrite=False.
    interface.import_fedb(source)
    assert not interface._obsolete_fedb_metadata
    assert xc.fluka.assemblies['test_assembly'].angle_deg == pytest.approx(90)
    assert xc.fluka.prototypes['test_prototype'].angle_deg == pytest.approx(90)
    assert (interface.fedb / 'assemblies' / 'test_assembly.lbp').read_text() == 'new geometry'


def test_custom_obsolete_fedb_metadata_is_preserved(fedb_interface, tmp_path):
    interface, template = fedb_interface
    path = _write_metadata(interface.fedb / 'metadata', 'custom_assembly.lbp.json',
                           series='custom', tag='assembly', angle=pi/2)
    old = path.read_bytes()
    interface._init_fedb()
    assert interface._obsolete_fedb_metadata == {path.name}
    assert path.read_bytes() == old
    source = FsPath(tmp_path / 'external')
    (source / 'assemblies').mkdir(parents=True)
    (source / 'materials').mkdir()
    (source / 'assemblies' / 'custom_assembly.lbp').write_text('external geometry')
    (source / 'materials' / 'materials.inp').write_text('external materials')
    with pytest.raises(RuntimeError, match='custom_assembly.lbp.json'):
        interface.import_fedb(source, overwrite=True)
    assert path.read_bytes() == old
    # An explicit correction by the owner restores access.
    _write_metadata(path.parent, path.name, series='custom', tag='assembly', angle_deg=90)
    interface._init_fedb()
    assert not interface._obsolete_fedb_metadata
    assert xc.fluka.assemblies['custom_assembly'].angle_deg == pytest.approx(90)
