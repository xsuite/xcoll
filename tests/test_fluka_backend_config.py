# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import json

import pytest

import xcoll as xc
from xcoll.xaux import FsPath
from xcoll.scattering_routines.fluka.environment import FlukaInterface


@pytest.fixture
def interface(tmp_path, monkeypatch):
    # A FLUKA interface with its own configuration file, without touching the user's one
    monkeypatch.setattr(FlukaInterface, '_config_dir', FsPath(tmp_path / 'config'))
    monkeypatch.setattr(FlukaInterface, '_data_dir', FsPath(tmp_path / 'data'))
    monkeypatch.setattr(FlukaInterface, '_lib_dir', FsPath(tmp_path / 'lib'))
    monkeypatch.setattr(FlukaInterface, '_init_fedb', lambda self: None)
    return FlukaInterface


def test_default_backend(interface):
    iface = interface()
    assert iface.backend == 'python'
    data = json.loads(iface.config_file.read_text())
    assert data['settings'] == {'backend': 'python'}


def test_backend_saved(interface, monkeypatch):
    monkeypatch.setattr(interface, 'pyflukaf_compiled', property(lambda self: True))
    iface = interface()
    iface.backend = 'fortran'
    assert json.loads(iface.config_file.read_text())['settings'] == {'backend': 'fortran'}
    assert interface().backend == 'fortran'
    with pytest.raises(ValueError):
        iface.backend = 'c++'


def test_fortran_backend_needs_compilation(interface, monkeypatch):
    monkeypatch.setattr(interface, 'pyflukaf_compiled', property(lambda self: False))
    iface = interface()
    with pytest.raises(RuntimeError, match='compile'):
        iface.backend = 'fortran'
    assert iface.backend == 'python'


def test_old_config_without_settings(interface):
    config = interface._config_dir / 'fluka.config.json'
    config.parent.mkdir(parents=True, exist_ok=True)
    old = {'paths': {'fluka': None, 'flukaserver': None, 'linebuilder': None},
           'read_only_paths': {'fedb': None}, 'optional_paths': {'flair': '/some/flair'}}
    config.write_text(json.dumps(old))
    iface = interface()
    assert iface.backend == 'python'
    assert iface._flair.as_posix() == '/some/flair'   # The paths are kept


def test_engine_backend_from_config(monkeypatch):
    engine = xc.fluka.engine
    monkeypatch.setattr(engine, '_backend', None)
    monkeypatch.setattr(xc.fluka.interface, '_backend', 'fortran')
    assert engine.backend == 'fortran'
    engine.backend = 'python'     # A session override wins over the config
    assert engine.backend == 'python'
    assert xc.fluka.interface.backend == 'fortran'
    engine.backend = None         # Back to the config
    assert engine.backend == 'fortran'
