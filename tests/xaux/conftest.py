# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import os
import getpass
from pathlib import Path
import uuid

import pytest
from xcoll.xaux.fs import FsPath, afs_accessible, eos_accessible


@pytest.fixture(autouse=True)
def _isolate_legacy_fs_tests(request, tmp_path, monkeypatch):
    if request.node.path.name not in ('test_fs.py', 'test_fs_api.py',
                                      'test_fs_afs.py', 'test_fs_eos.py'):
        yield
        return
    from xcoll.xaux import fs
    for flag in ('_skip_afs_software', '_skip_eos_software', '_force_xrdcp', '_force_eoscmd'):
        monkeypatch.setattr(fs, flag, False)
    monkeypatch.chdir(tmp_path)
    home = tmp_path / 'home'
    home.mkdir()
    monkeypatch.setenv('HOME', str(home))
    yield


@pytest.fixture
def test_user(request):
    user = getpass.getuser()
    paths = {'test_user': user}
    created = []
    try:
        for kind, accessible in (('afs', afs_accessible), ('eos', eos_accessible)):
            # Non-access tests and pure parsing tests still need realistic
            # namespace paths, without touching shared storage.
            default = f'/{kind}/cern.ch/user/{user[0]}/{user}' if kind == 'afs' else f'/eos/user/{user[0]}/{user}'
            paths[f'{kind}_path'] = default + '/xcoll-test-' + uuid.uuid4().hex
            paths[f'skip_{kind}'] = True
            root = request.config.getoption(f'--{kind}-test-dir')
            if not root or not accessible:
                continue
            root = FsPath(root).expanduser().absolute()
            if not Path(root).is_dir():
                pytest.fail(f'Requested scratch directory {root} is not accessible through a mount.')
            scratch = root / ('xcoll-test-' + uuid.uuid4().hex)
            scratch.mkdir()
            created.append(scratch)
            paths[f'{kind}_path'] = str(scratch)
            paths[f'skip_{kind}'] = False
        yield paths
    finally:
        for path in reversed(created):
            path.rmtree()
