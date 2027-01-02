# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import json

import pytest

from xcoll.xaux import FsPath
from xcoll.xaux.fileio import _atomic_copy, _atomic_json_dump
from xcoll.xaux.filelock import FileLock


pytestmark = pytest.mark.xaux


def test_atomic_copy(tmp_path):
    source = tmp_path / 'source'
    target = tmp_path / 'target'
    source.write_bytes(b'new contents')
    target.write_bytes(b'old contents')
    _atomic_copy(source, target)
    assert target.read_bytes() == source.read_bytes()
    assert set(tmp_path.iterdir()) == {source, target}
    with pytest.raises(FileNotFoundError):
        _atomic_copy(tmp_path / 'missing', target)
    assert target.read_bytes() == source.read_bytes()
    assert set(tmp_path.iterdir()) == {source, target}


def test_atomic_json_dump_integrity(tmp_path):
    target = tmp_path / 'data.json'
    target.write_text('{}')
    lock = FileLock(tmp_path / 'lock', protected_file=target)
    with lock:
        target.write_text('{"external": true}')
        with pytest.raises(RuntimeError, match='Protected file changed'):
            _atomic_json_dump({'new': True}, target, before_replace=lock.check_integrity)
    assert json.loads(target.read_text()) == {'external': True}
    assert set(tmp_path.iterdir()) == {target, tmp_path / 'lock'}
    with lock:
        _atomic_json_dump({'new': True}, target, before_replace=lock.check_integrity)
    assert json.loads(target.read_text()) == {'new': True}


def test_atomic_copy_integrity(tmp_path):
    source = tmp_path / 'source'
    target = tmp_path / 'target'
    source.write_bytes(b'new contents')
    target.write_bytes(b'old contents')
    lock = FileLock(tmp_path / 'lock', protected_file=target)
    with lock:
        target.write_bytes(b'external contents')
        with pytest.raises(RuntimeError, match='Protected file changed'):
            _atomic_copy(source, target, before_replace=lock.check_integrity)
    assert target.read_bytes() == b'external contents'
    assert set(tmp_path.iterdir()) == {source, target, tmp_path / 'lock'}
    with lock:
        _atomic_copy(source, target, before_replace=lock.check_integrity)
    assert target.read_bytes() == source.read_bytes()


def test_partial_copy_does_not_replace_destination(tmp_path, monkeypatch):
    source = tmp_path / 'source'
    target = tmp_path / 'target'
    source.write_bytes(b'new contents')
    target.write_bytes(b'old contents')

    def fail_copy(self, destination, **kwargs):
        destination.write_bytes(b'partial')
        raise OSError('copy interrupted')

    monkeypatch.setattr(type(FsPath(source)), 'copy_to', fail_copy)
    with pytest.raises(OSError, match='copy interrupted'):
        _atomic_copy(source, target)
    assert target.read_bytes() == b'old contents'
    assert set(tmp_path.iterdir()) == {source, target}
