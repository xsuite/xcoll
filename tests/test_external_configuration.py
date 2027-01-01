# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import json
import os
import subprocess
import sys

import pytest

from xcoll import _config
from xcoll.package_env import BaseInterface
from xcoll.scattering_routines.geant4.environment import Geant4Interface


pytestmark = pytest.mark.xcother


def test_environment_storage(monkeypatch, tmp_path):
    for key in ['XCOLL_PATH', 'XCOLL_CONFIG_PATH', 'XCOLL_CONFIG_FILE',
                'XCOLL_LIB_PATH', 'XCOLL_DATA_PATH']:
        monkeypatch.delenv(key, raising=False)
    monkeypatch.setenv('HOME', str(tmp_path))
    monkeypatch.setattr(sys, 'prefix', str(tmp_path / 'one' / 'env'))
    config1, _, data1, lib1 = _config._storage_paths()
    monkeypatch.setattr(sys, 'prefix', str(tmp_path / 'two' / 'env'))
    config2, _, data2, lib2 = _config._storage_paths()
    assert config1 != config2
    assert lib1 != lib2
    assert data1 == data2
    assert not (tmp_path / '.xcoll').exists()
    monkeypatch.setenv('XCOLL_LIB_PATH', str(tmp_path / 'shared'))
    assert _config._storage_paths()[3] == tmp_path / 'shared' / _config.__version__


def test_import_does_not_create_storage(tmp_path):
    env = dict(os.environ, XCOLL_PATH=str(tmp_path / 'xcoll'))
    for key in ['XCOLL_CONFIG_PATH', 'XCOLL_CONFIG_FILE', 'XCOLL_LIB_PATH', 'XCOLL_DATA_PATH']:
        env.pop(key, None)
    subprocess.run([sys.executable, '-c', 'import xcoll'], env=env, check=True)
    assert not (tmp_path / 'xcoll').exists()


def test_persistent_settings(monkeypatch, tmp_path):
    file = _config.FsPath(tmp_path / 'config.json')
    monkeypatch.setattr(BaseInterface, '_config_file', file)
    monkeypatch.setattr(BaseInterface, '_legacy_config_dir', _config.FsPath(tmp_path / 'legacy'))
    monkeypatch.delenv('XCOLL_BDSIM_PATH', raising=False)
    monkeypatch.delenv('XCOLL_GEANT4_PATH', raising=False)
    first = Geant4Interface()
    second = Geant4Interface()
    first.bdsim = tmp_path / 'bdsim'
    second.geant4 = tmp_path / 'geant4-config'
    saved = json.loads(file.read_text())
    assert saved['geant4'] == {'bdsim': str(tmp_path / 'bdsim'),
                               'geant4': str(tmp_path / 'geant4-config')}
    monkeypatch.setenv('XCOLL_BDSIM_PATH', str(tmp_path / 'override'))
    assert Geant4Interface().bdsim == tmp_path / 'override'
    assert json.loads(file.read_text()) == saved
    monkeypatch.delenv('XCOLL_BDSIM_PATH')
    assert Geant4Interface().bdsim == tmp_path / 'bdsim'


def test_concurrent_config_updates(tmp_path):
    file = tmp_path / 'config.json'
    env = dict(os.environ, XCOLL_CONFIG_FILE=str(file))
    script = ('import sys; from xcoll import _config; '
              '_config._update_config(_config._config_file, _config._legacy_config_dir, '
              'sys.argv[1], sys.argv[2], _config.FsPath(sys.argv[3]))')
    settings = [('fluka', 'fluka', '/opt/fluka'), ('geant4', 'bdsim', '/opt/bdsim'),
                ('fluka', 'linebuilder', '/opt/linebuilder')]
    workers = []
    try:
        for setting in settings:
            workers.append(subprocess.Popen([sys.executable, '-c', script, *setting], env=env))
        for worker in workers:
            assert worker.wait(timeout=120) == 0
    finally:
        for worker in workers:
            if worker.poll() is None:
                worker.kill()
            worker.wait()
    saved = json.loads(file.read_text())
    for section, key, value in settings:
        assert saved[section][key] == value


def test_legacy_config(monkeypatch, tmp_path):
    monkeypatch.delenv('XCOLL_CONFIG_FILE', raising=False)
    directory = _config.FsPath(tmp_path / 'legacy')
    old = directory / _config.__version__ / 'fluka.config.json'
    old.parent.mkdir(parents=True)
    old.write_text(json.dumps({'paths': {'fluka': '/opt/fluka/bin/rfluka'},
                               'optional_paths': {}, 'read_only_paths': {}}))
    file = _config.FsPath(tmp_path / 'new' / 'config.json')
    assert _config._read_config(file, directory)['fluka']['fluka'] == '/opt/fluka/bin/rfluka'
    assert not file.exists()
    _config._update_config(file, directory, 'geant4', 'bdsim', _config.FsPath('/opt/bdsim'))
    assert _config._read_config(file, directory)['fluka']['fluka'] == '/opt/fluka/bin/rfluka'
    assert old.exists()


def test_invalid_config_is_not_overwritten(tmp_path):
    file = _config.FsPath(tmp_path / 'config.json')
    file.write_text('broken')
    with pytest.raises(ValueError, match='Invalid Xcoll configuration'):
        _config._update_config(file, tmp_path, 'fluka', 'fluka', _config.FsPath('/opt/fluka'))
    assert file.read_text() == 'broken'


def test_config_symlink(tmp_path):
    target = tmp_path / 'real' / 'config.json'
    target.parent.mkdir()
    target.write_text('{}')
    alias = tmp_path / 'alias.json'
    alias.symlink_to(target)
    _config._update_config(alias, tmp_path, 'fluka', 'fluka', _config.FsPath('/opt/fluka'))
    assert alias.is_symlink()
    assert json.loads(target.read_text()) == {'fluka': {'fluka': '/opt/fluka'}}
    assert target.with_suffix('.json.lock').exists()
    assert not alias.with_suffix('.json.lock').exists()


def test_explicit_storage_does_not_require_home(monkeypatch, tmp_path):
    monkeypatch.setenv('XCOLL_PATH', str(tmp_path))
    for key in ['XCOLL_CONFIG_PATH', 'XCOLL_CONFIG_FILE', 'XCOLL_LIB_PATH', 'XCOLL_DATA_PATH']:
        monkeypatch.delenv(key, raising=False)
    def no_home(cls):
        raise RuntimeError('No home directory')
    monkeypatch.setattr(_config.FsPath, 'home', classmethod(no_home))
    config, _, data, lib = _config._storage_paths()
    assert config == tmp_path / 'config' / 'config.json'
    assert data == tmp_path / 'data'
    assert lib == tmp_path / 'lib' / _config.__version__
    assert not config.parent.exists()


def test_config_external_change_is_not_overwritten(tmp_path, monkeypatch):
    file = _config.FsPath(tmp_path / 'config.json')
    file.write_text('{}')
    external = '{"fluka": {"flair": "/opt/flair"}}'
    read_config = _config._read_config

    def read_and_modify(path, legacy_dir):
        data = read_config(path, legacy_dir)
        path.write_text(external)
        return data

    monkeypatch.setattr(_config, '_read_config', read_and_modify)
    with pytest.raises(RuntimeError, match='Protected file changed'):
        _config._update_config(file, tmp_path, 'fluka', 'fluka', _config.FsPath('/opt/fluka'))
    assert file.read_text() == external
