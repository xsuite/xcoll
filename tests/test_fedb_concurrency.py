# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import json
import os
import subprocess
import sys

import pytest

from xcoll.xaux.fileio import _atomic_json_dump
from xcoll.xaux import FsPath


pytestmark = pytest.mark.xcother


def test_concurrent_fedb_initialisation(tmp_path):
    fedb = tmp_path / 'fedb'
    env = dict(os.environ, XCOLL_PATH=str(tmp_path / 'xcoll'),
               XCOLL_FEDB_PATH=str(fedb), XCOLL_FEDB_READONLY='0')
    for key in ['XCOLL_CONFIG_PATH', 'XCOLL_CONFIG_FILE', 'XCOLL_FLUKA_PATH',
                'XCOLL_FLUKASERVER_PATH', 'XCOLL_LINEBUILDER_PATH', 'XCOLL_FLAIR_PATH']:
        env.pop(key, None)
    script = 'import xcoll as xc; xc.fluka.interface._assert_fedb_metadata_current()'
    workers = []
    try:
        for _ in range(4):
            workers.append(subprocess.Popen([sys.executable, '-c', script], env=env))
        for worker in workers:
            assert worker.wait(timeout=120) == 0
    finally:
        for worker in workers:
            if worker.poll() is None:
                worker.kill()
            worker.wait()
    metadata = list((fedb / 'metadata').glob('*_*.json'))
    assert metadata
    for file in metadata:
        assert 'angle' not in json.loads(file.read_text())

    # A prepared database can also be loaded without creating a lock file.
    (fedb / '.xcoll.lock').unlink(missing_ok=True)
    before = {p.relative_to(fedb): p.stat().st_mtime_ns for p in fedb.rglob('*')}
    env['XCOLL_FEDB_READONLY'] = '1'
    subprocess.run([sys.executable, '-c', script], env=env, check=True)
    after = {p.relative_to(fedb): p.stat().st_mtime_ns for p in fedb.rglob('*')}
    assert before == after


def test_failed_metadata_write_preserves_previous_file(tmp_path):
    path = FsPath(tmp_path / 'test_metadata.json')
    _atomic_json_dump({'angle_deg': 90}, path)
    with pytest.raises(TypeError):
        _atomic_json_dump({'angle_deg': object()}, path)
    assert json.loads(path.read_text()) == {'angle_deg': 90}
    assert list(tmp_path.iterdir()) == [path]
