# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import errno
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from subprocess import CompletedProcess

import pytest

from xcoll.xaux import FsPath
from xcoll.xaux.fs import AfsPath, EosPath, LocalPath, cp, mv, size_expand
from xcoll.xaux.fs import io, eos_methods


pytestmark = pytest.mark.xaux


def test_lexical_equality_and_hash(tmp_path):
    file = FsPath(tmp_path / 'file')
    file.touch()
    link = FsPath(tmp_path / 'link')
    link.symlink_to(file)
    assert file == Path(file)
    assert hash(file) == hash(Path(file))
    assert file != link
    assert file.samefile(link)
    assert len({file, link}) == 2
    assert file.resolve() == link.resolve()


def test_path_operations_are_thread_safe(tmp_path):
    def check(i):
        for _ in range(100):
            local = FsPath(tmp_path) / f'f{i}'
            assert isinstance(local, LocalPath)
            assert local.parent == tmp_path
            afs = FsPath('/afs/cern.ch/user') / f'f{i}'
            assert isinstance(afs, AfsPath)
            eos = FsPath('root://eosuser.cern.ch//eos/user/a') / f'f{i}'
            assert isinstance(eos, EosPath)
            assert eos.eos_path.endswith(f'/a/f{i}')
    with ThreadPoolExecutor(max_workers=8) as pool:
        list(pool.map(check, range(16)))


def test_symlink_creation_and_removal(tmp_path):
    directory = FsPath(tmp_path / 'directory')
    directory.mkdir()
    (directory / 'keep').write_text('keep')
    link = FsPath(tmp_path / 'link')
    link.symlink_to('directory')
    assert link.is_dir() and link.is_symlink()
    with pytest.raises(NotADirectoryError):
        link.rmtree()
    with pytest.raises(FileExistsError):
        link.symlink_to('another')
    assert (directory / 'keep').read_text() == 'keep'
    link.unlink()
    assert directory.exists()
    broken = FsPath(tmp_path / 'broken')
    broken.symlink_to('absent')
    assert broken.lexists() and not broken.exists()
    broken.unlink(missing_ok=True)
    assert not broken.lexists()


def test_flush_does_not_touch_or_create(tmp_path):
    file = FsPath(tmp_path / 'file')
    with pytest.raises(FileNotFoundError):
        file.flush()
    assert not file.exists()
    file.write_text('data')
    before = file.stat().st_mtime_ns
    file.flush()
    assert file.stat().st_mtime_ns == before


@pytest.mark.parametrize('bad', ['root://eosuser.cern.ch', 'root:/eosuser',
                                 'root://eosuser.cern.ch/eos/user/a',
                                 'root://eosuser.cern.ch//eos/project/a'])
def test_invalid_eos_url(bad):
    with pytest.raises(ValueError):
        EosPath(bad)


def test_eos_instance_root():
    assert EosPath('/eos/user').eos_path == '/eos/user'
    assert EosPath('/eos/home-i04/a/test').eos_path == '/eos/user/a/test'
    assert EosPath('root://eosuser.cern.ch//eos/user/a/test').eos_path == '/eos/user/a/test'


def test_copy_move_and_overlap(tmp_path):
    src = FsPath(tmp_path / 'src')
    src.mkdir()
    (src / 'empty').mkdir()
    (src / 'file').write_text('hello')
    dst = FsPath(tmp_path / 'dst')
    cp(src, dst, recursive=True, method='mount')
    assert (dst / 'empty').is_dir()
    assert (dst / 'file').read_text() == 'hello'
    with pytest.raises(OSError):
        cp(src, src / 'empty' / 'nested', recursive=True, method='mount')
    with pytest.raises((OSError, ValueError)):
        mv(src, src / 'empty', method='mount')
    assert (src / 'file').read_text() == 'hello'
    mv(src, tmp_path / 'moved', method='mount')
    assert not src.exists()
    assert (tmp_path / 'moved' / 'file').read_text() == 'hello'


def test_move_symlink_does_not_delete_target(tmp_path):
    directory = FsPath(tmp_path / 'dir')
    directory.mkdir()
    (directory / 'file').write_text('data')
    link = FsPath(tmp_path / 'link')
    link.symlink_to(directory)
    destination = tmp_path / 'dest'
    mv(link, destination, follow_symlinks=False, method='mount')
    assert not link.lexists()
    assert destination.is_symlink()
    assert (directory / 'file').read_text() == 'data'


def test_failed_overwrite_never_deletes_source(tmp_path, monkeypatch):
    source = FsPath(tmp_path / 'src')
    target = FsPath(tmp_path / 'dst')
    source.write_text('new')
    target.write_text('old')
    monkeypatch.setattr(io, '_methods', lambda *args: ['xrdcp'])
    def fail(*args, **kwargs):
        return CompletedProcess(args[0], 1, b'', b'permission denied')
    monkeypatch.setattr(io, 'run', fail)
    with pytest.raises(OSError, match='permission denied'):
        mv(source, target)
    assert source.read_text() == 'new'
    assert target.read_text() == 'old'


def test_fallback_retries_failed_overwrite(tmp_path, monkeypatch):
    source = FsPath(tmp_path / 'src')
    target = FsPath(tmp_path / 'dst')
    source.write_text('new')
    target.write_text('old')
    monkeypatch.setattr(io, '_methods', lambda *args: ['xrdcp', 'mount'])
    monkeypatch.setattr(io, 'run', lambda *a, **k: CompletedProcess(a[0], 1, b'', b'failed'))
    with pytest.warns(RuntimeWarning, match='fallback'):
        mv(source, target)
    assert not source.exists()
    assert target.read_text() == 'new'


def test_eos_failure_is_not_missing(monkeypatch):
    monkeypatch.setitem(eos_methods.__dict__, '_eoscmd_installed', True)
    monkeypatch.setitem(eos_methods.__dict__, '_eos_mounted', False)
    monkeypatch.setattr(eos_methods, 'run', lambda *a, **k: CompletedProcess(a[0], 1, b'', b'failed to stat: Permission denied'))
    with pytest.raises(OSError, match='Permission denied'):
        eos_methods._get_type(EosPath('/eos/user/a/private'))


def test_eos_broken_link_unlink(monkeypatch):
    calls = []
    path = EosPath('/eos/user/a/link')
    monkeypatch.setattr(EosPath, 'is_symlink', lambda self: True)
    monkeypatch.setattr(EosPath, 'exists', lambda self, **kwargs: False)
    monkeypatch.setitem(eos_methods.__dict__, 'eos_accessible', True)
    monkeypatch.setattr(eos_methods, '_run_eos', lambda cmd, **kwargs: (calls.append(cmd) or True, ''))
    path.unlink(missing_ok=True)
    assert calls == [['eos', 'rm', path.eos_path]]


def test_decimal_size():
    assert size_expand('1.5 KB') == 1500
    assert size_expand('1.5k', binary=True) == 1536
    with pytest.raises(ValueError):
        size_expand('1k2')
