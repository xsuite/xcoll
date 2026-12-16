# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

"""Backend dispatch tests; no CERN credentials or mounted remote storage needed."""

import os
import shutil
import stat
import subprocess
import sys
from pathlib import Path
from subprocess import CompletedProcess

import pytest

from xcoll.xaux.fs import FsPath, EosPath, AfsPath, cp, mv
from xcoll.xaux import fs
from xcoll.xaux.fs import afs, eos, eos_methods, fs_methods, io

pytestmark = pytest.mark.xaux


def test_discovery_is_lazy(tmp_path):
    # Load the actual filesystem package in a fresh interpreter, without
    # importing unrelated Xsuite modules that can perform their own probes.
    script = r'''
import importlib.util
import shutil
import subprocess
import sys
from pathlib import Path
seen = []
def which(command):
    seen.append(command)
    return '/bin/xrdcp' if command == 'xrdcp' else None
shutil.which = which
subprocess.run = lambda *a, **k: (_ for _ in ()).throw(AssertionError(a))
original = Path.is_dir
def is_dir(self):
    if str(self) in ('/afs', '/eos'):
        seen.append(str(self))
        return False
    return original(self)
Path.is_dir = is_dir
spec = importlib.util.spec_from_file_location('fs_test', sys.argv[1],
    submodule_search_locations=[str(Path(sys.argv[1]).parent)])
fs = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = fs
spec.loader.exec_module(fs)
root = fs.FsPath(sys.argv[2])
(root / 'src').write_text('data')
fs.cp(root / 'src', root / 'dst')
fs.FsPath('/afs/cern.ch/user')
fs.FsPath('/eos/user/a')
assert not seen, seen
assert fs.afs_accessible is True
assert fs.eos_accessible is True
assert seen.count('xrdcp') == 1, seen
assert seen.count('/afs') == seen.count('/eos') == 1, seen
previous = seen[:]
assert fs.afs_accessible and fs.eos_accessible
assert previous == seen, seen
'''
    env = os.environ.copy()
    env.pop('XCOLL_AFS_ROOT', None)
    env.pop('XCOLL_AFS_XROOTD_URL', None)
    subprocess.run([sys.executable, '-c', script, fs.__file__, str(tmp_path)],
                   env=env, check=True, timeout=30)


@pytest.mark.parametrize('which', ['xrdcp', 'fs'])
def test_afs_accessible_without_mount(monkeypatch, which):
    monkeypatch.setitem(afs.__dict__, '_afs_mounted', False)
    monkeypatch.setitem(afs.__dict__, '_fs_installed', which == 'fs')
    monkeypatch.setitem(afs.__dict__, '_xrdcp_installed', which == 'xrdcp')
    assert afs.afs_accessible is True
    assert fs.afs_accessible is True


def test_eos_version_and_oldfind_lazy(monkeypatch):
    monkeypatch.setitem(eos_methods.__dict__, '_eoscmd_installed', True)
    calls = []
    def run(command, **kwargs):
        calls.append(command)
        return (CompletedProcess(command, 255, b'', b'EOS client 9.1.2-rc1')
                if command[-1] == '--version' else CompletedProcess(command, 1, b'', b''))
    monkeypatch.setattr(eos_methods, 'run', run)
    eos_methods._get_eos_version.cache_clear()
    eos_methods._get_eos_find_arg.cache_clear()
    try:
        assert eos_methods._eos_version == '9.1.2'
        assert eos_methods._eos_version_int == 9001002
        assert calls == [['eos', '--version']]
        assert eos_methods._eos_arg_for_find == 'oldfind'
        assert eos_methods._eos_arg_for_find == 'oldfind'
        assert calls == [['eos', '--version'], ['eos', 'oldfind']]
    finally:
        eos_methods._get_eos_version.cache_clear()
        eos_methods._get_eos_find_arg.cache_clear()


@pytest.mark.parametrize('message', [b'failed to stat', b'error: failed to stat.',
                                     b'error: failed to stat /eos/user/a/missing',
                                     b'No such file or directory'])
@pytest.mark.parametrize('stream', ['stdout', 'stderr'])
def test_eos_missing_legacy_and_new(monkeypatch, message, stream):
    monkeypatch.setitem(eos_methods.__dict__, '_eoscmd_installed', True)
    monkeypatch.setitem(eos_methods.__dict__, '_eos_mounted', False)
    monkeypatch.setattr(fs, '_skip_eos_software', False)
    stdout = message if stream == 'stdout' else b''
    stderr = message if stream == 'stderr' else b''
    monkeypatch.setattr(eos_methods, 'run',
                        lambda *a, **k: CompletedProcess(a[0], 1, stdout, stderr))
    with pytest.raises(FileNotFoundError):
        eos_methods._get_type(EosPath('/eos/user/a/missing'))


@pytest.mark.parametrize('message', [
    b'error: failed to stat /eos/user/a/other',
    b'error: failed to stat /eos/user/a/missing: connection reset',
    b'error: failed to stat /eos/user/a/missing: Permission denied',
])
def test_eos_stat_failure_is_not_missing(monkeypatch, message):
    monkeypatch.setitem(eos_methods.__dict__, '_eoscmd_installed', True)
    monkeypatch.setitem(eos_methods.__dict__, '_eos_mounted', False)
    monkeypatch.setattr(fs, '_skip_eos_software', False)
    monkeypatch.setattr(eos_methods, 'run',
                        lambda *a, **k: CompletedProcess(a[0], 1, b'', message))
    with pytest.raises(OSError) as exc:
        eos_methods._get_type(EosPath('/eos/user/a/missing'))
    assert not isinstance(exc.value, FileNotFoundError)
    if b'Permission denied' in message:
        assert isinstance(exc.value, PermissionError)


@pytest.mark.parametrize('target', [
    'relative_file.txt',
    '/afs/cern.ch/user/a/xcoll-test/file.txt',
    '/eos/home-a/xcoll-test/file.txt',
])
def test_eos_symlink_command(monkeypatch, target):
    monkeypatch.setitem(eos_methods.__dict__, '_eoscmd_installed', True)
    monkeypatch.setattr(fs, '_skip_eos_software', False)
    calls = []

    def run(command, **kwargs):
        calls.append(command)
        return CompletedProcess(command, 0, b'', b'')

    monkeypatch.setattr(eos_methods, 'run', run)
    link = EosPath('/eos/user/a/xcoll-test/link')
    link.symlink_to(target)
    assert calls == [['eos', 'ln', link.eos_path, target]]


@pytest.fixture
def fake_eos_mount(tmp_path, monkeypatch, request):
    # Canonical namespace /eos/... and native mounted name are deliberately
    # different, as on installations with mount aliases.
    root = tmp_path / 'eos-mount'
    (root / 'user').mkdir(parents=True)
    server_root = tmp_path / 'eos-server' if getattr(request, 'param', False) else root
    (server_root / 'user').mkdir(parents=True, exist_ok=True)
    monkeypatch.setattr(eos, '_eos_path', root)
    monkeypatch.setattr(eos_methods, '_eos_path', root)
    monkeypatch.setitem(eos_methods.__dict__, '_eos_mounted', True)
    monkeypatch.setitem(eos_methods.__dict__, '_eoscmd_installed', True)
    monkeypatch.setitem(eos_methods.__dict__, '_eos_version_int', 5005008)
    monkeypatch.setitem(fs_methods.__dict__, '_xrdcp_installed', True)
    monkeypatch.setitem(fs_methods.__dict__, '_xrdfs_installed', False)
    # A real client is not available here. The fake implements the documented
    # trailing-slash directory convention and records the exact commands.
    calls = []
    def native(name):
        if name.startswith('root://'):
            name = '/' + name.split('//', 2)[2].lstrip('/')
        if name.startswith('/eos/'):
            assert '..' not in Path(name).parts, name
            return server_root / name.removeprefix('/eos/')
        return Path(name)

    def metadata(command, **kwargs):
        path = native(command[-1])
        operation = command[1]
        if operation == 'stat':
            try:
                info = path.lstat()
            except FileNotFoundError:
                return CompletedProcess(command, 1, b'',
                                        ('error: failed to stat ' + command[-1]).encode())
            if stat.S_ISLNK(info.st_mode):
                output = f"File: '{command[-1]}' symbolic link"
            elif stat.S_ISDIR(info.st_mode):
                output = f"File: '{command[-1]}' directory"
            else:
                output = f"File: '{command[-1]}' Size: {info.st_size} regular file"
        elif operation == 'ls':
            output = '\n'.join(child.name for child in sorted(path.iterdir()))
        elif operation == 'mkdir':
            path.mkdir(parents=True, exist_ok=True)
            output = ''
        elif operation == 'rm':
            if '-r' in command:
                shutil.rmtree(path)
            else:
                path.unlink()
            output = ''
        else:
            raise AssertionError(command)
        return CompletedProcess(command, 0, output.encode(), b'')

    monkeypatch.setattr(eos_methods, 'run', metadata)

    def run(command, **kwargs):
        calls.append(command)
        src, dst = map(native, command[-2:])
        if '-r' in command:
            assert all(arg.endswith('/') for arg in command[-2:])
            shutil.copytree(src, dst, dirs_exist_ok=True)
        else:
            shutil.copy2(src, dst)
        return CompletedProcess(command, 0, b'', b'')
    monkeypatch.setattr(io, 'run', run)
    return FsPath(root / 'user'), calls


@pytest.mark.parametrize('method, version, expected_calls', [
    ('xrdcp', 5002021, 1), ('eoscmd', 9000000, 1), ('eoscmd', 5002021, 24),
])
def test_recursive_fast_paths(tmp_path, monkeypatch, fake_eos_mount,
                              method, version, expected_calls):
    remote, calls = fake_eos_mount
    source = remote / 'tree'
    Path(source).mkdir()
    (Path(source) / 'nested').mkdir()
    (Path(source) / 'empty').mkdir()
    for i in range(24):
        (Path(source) / 'nested' / str(i)).write_text(str(i))
    monkeypatch.setitem(eos_methods.__dict__, '_eos_version_int', version)
    destination = tmp_path / 'renamed'
    cp(source, destination, recursive=True, method=method)
    assert len(calls) == expected_calls
    assert (destination / 'empty').is_dir()
    assert all((destination / 'nested' / str(i)).read_text() == str(i) for i in range(24))
    if expected_calls == 1:
        assert '-r' in calls[0]
    else:
        assert all('-r' not in cmd for cmd in calls)


@pytest.mark.parametrize('method', ['xrdcp', 'eoscmd'])
def test_move_eos_directory_to_grandparent(tmp_path, fake_eos_mount, method):
    remote, calls = fake_eos_mount
    alias = FsPath(tmp_path / 'eos_link')
    alias.symlink_to(remote)
    source = alias / 'container' / 'tree'
    Path(source).mkdir(parents=True)
    (Path(source) / 'data').write_text('data')
    destination = source / '../..'
    assert destination.eos_path == remote.eos_path
    source.move_to(destination, method=method)
    assert not Path(source).exists()
    assert (Path(remote) / 'tree' / 'data').read_text() == 'data'
    assert len(calls) == 1


def test_eos_dotdot_preserves_final_symlink(fake_eos_mount):
    remote, _ = fake_eos_mount
    directory = Path(remote) / 'directory'
    directory.mkdir()
    (directory / 'child').mkdir()
    link = directory / 'link'
    link.symlink_to(directory / 'child')
    assert FsPath(link).eos_path == remote.eos_path + '/directory/link'
    assert FsPath(link / '..').eos_path == remote.eos_path + '/directory'


def test_modern_eos_recursive_upload(tmp_path, monkeypatch, fake_eos_mount):
    remote, calls = fake_eos_mount
    monkeypatch.setitem(eos_methods.__dict__, '_eos_version_int', 9000000)
    source = FsPath(tmp_path / 'tree')
    source.mkdir()
    (source / 'empty').mkdir()
    (source / 'data').write_text('abc')
    cp(source, remote / 'renamed', recursive=True, method='eoscmd')
    assert len(calls) == 1 and calls[0][:3] == ['eos', 'cp', '-r']
    assert (Path(remote) / 'renamed' / 'data').read_text() == 'abc'
    assert (Path(remote) / 'renamed' / 'empty').is_dir()


@pytest.mark.parametrize('status', [0, 1])
def test_failed_or_incomplete_recursive_move_preserves_source(tmp_path, monkeypatch,
                                                               fake_eos_mount, status):
    remote, _ = fake_eos_mount
    source = remote / 'tree'
    Path(source).mkdir()
    (Path(source) / 'data').write_text('new content')
    destination = tmp_path / 'dst'
    # Pretend the recursive command failed or omitted the source file despite
    # reporting success. An existing destination is not proof of success.
    def fail(command, **kwargs):
        return CompletedProcess(command, status, b'', b'failed')
    monkeypatch.setattr(io, 'run', fail)
    with pytest.raises(OSError):
        mv(source, destination, method='xrdcp')
    assert (Path(source) / 'data').read_text() == 'new content'


@pytest.mark.parametrize('kind', ['eos', 'afs'])
def test_unmounted_xrootd_copy(tmp_path, monkeypatch, kind):
    monkeypatch.setitem(eos_methods.__dict__, '_eoscmd_installed', False)
    monkeypatch.setitem(eos_methods.__dict__, '_eos_mounted', False)
    monkeypatch.setitem(afs.__dict__, '_afs_mounted', False)
    monkeypatch.setitem(fs_methods.__dict__, '_xrdcp_installed', True)
    monkeypatch.setitem(fs_methods.__dict__, '_xrdfs_installed', True)
    if kind == 'afs':
        root = tmp_path / 'unmounted-afs'
        monkeypatch.setattr(afs, '_afs_path', root)
        monkeypatch.setenv('XCOLL_AFS_XROOTD_URL', 'root://afs.example.org')
        source = AfsPath(root / 'cern.ch/user/a/file')
        expected_url = 'root://afs.example.org/' + str(source.resolve())
    else:
        root = tmp_path / 'unmounted-eos'
        monkeypatch.setattr(eos, '_eos_path', root)
        monkeypatch.setattr(eos_methods, '_eos_path', root)
        source = EosPath(root / 'user/a/file')
        expected_url = source.eos_path_full
    meta_calls = []
    def stat_cmd(command, **kwargs):
        meta_calls.append(command)
        return CompletedProcess(command, 0, b'Size: 3\nFlags: 48 (IsReadable|IsWritable)\n', b'')
    monkeypatch.setattr(fs_methods, 'run', stat_cmd)
    assert source.exists() and source.is_file() and not source.is_dir()
    def copy_cmd(command, **kwargs):
        assert command[0] == 'xrdcp' and command[-2] == expected_url
        Path(command[-1]).write_text('abc')
        return CompletedProcess(command, 0, b'', b'')
    monkeypatch.setattr(io, 'run', copy_cmd)
    source.copy_to(tmp_path / 'copied', method='xrdcp')
    assert (tmp_path / 'copied').read_text() == 'abc'
    assert meta_calls and all(cmd[0] == 'xrdfs' for cmd in meta_calls)
    with pytest.raises(NotImplementedError, match='symlink-safe'):
        mv(source, tmp_path / 'moved', method='xrdcp')
    assert not (tmp_path / 'moved').exists()


def test_xrdfs_missing_and_permission_error(monkeypatch):
    path = EosPath('/eos/user/a/file')
    monkeypatch.setattr(fs_methods, 'run', lambda *a, **k: CompletedProcess(a[0], 1, b'', b'[3011] No such file or directory'))
    assert fs_methods._xrdfs_stat(path) is None
    monkeypatch.setattr(fs_methods, 'run', lambda *a, **k: CompletedProcess(a[0], 1, b'', b'[3010] Permission denied'))
    with pytest.raises(PermissionError):
        fs_methods._xrdfs_stat(path)


def test_shell_copy_contract(tmp_path):
    src = FsPath(tmp_path / 'file1')
    src.write_text('new')
    file2 = FsPath(tmp_path / 'file2')
    cp(src, file2)
    assert file2.read_text() == 'new'
    file2.write_text('old')
    link = FsPath(tmp_path / 'link')
    link.symlink_to(file2)
    cp(src, link)
    assert link.is_symlink() and file2.read_text() == 'new'
    with pytest.raises(OSError, match='same file'):
        cp(file2, link)
    with pytest.raises(NotADirectoryError):
        cp(src, file2, link)
    directory = FsPath(tmp_path / 'dir1')
    directory.mkdir()
    dirlink = FsPath(tmp_path / 'dirlink')
    dirlink.symlink_to(directory)
    cp(src, file2, dirlink)
    assert (directory / src.name).exists() and (directory / file2.name).exists()
    assert cp(directory, src).startswith('cp: -r not specified')
    with pytest.raises(NotADirectoryError):
        cp(directory, src, recursive=True)
    dir2 = FsPath(tmp_path / 'dir2')
    cp(directory, dir2, recursive=True)
    assert (dir2 / src.name).exists()
    cp(directory, dir2, recursive=True)
    assert (dir2 / directory.name / src.name).exists()


def test_recursive_move_into_existing_directory_uses_per_file_copy(tmp_path, fake_eos_mount):
    remote, calls = fake_eos_mount
    source = remote / 'tree'
    Path(source).mkdir()
    (Path(source) / 'data').write_text('new')
    destination = tmp_path / 'dst'
    (destination / 'tree').mkdir(parents=True)
    (destination / 'tree' / 'data').write_text('old')
    # Use native source removal in this simulated mount; no real eos CLI.
    # The transfer fast path must not use a pre-existing directory as proof
    # that the client copied the tree with the right layout.
    result = io._copy_remote(source, FsPath(destination / 'tree'), True, True,
                             'xrdcp', moving=True)
    assert '-r' not in calls[0]
    assert (destination / 'tree' / 'data').read_text() == 'new'


@pytest.mark.parametrize('fake_eos_mount', [True], indirect=True)
@pytest.mark.parametrize('method', ['xrdcp', 'eoscmd'])
@pytest.mark.parametrize('data', [b'', b'new contents'])
def test_server_verified_move_with_stale_mount(tmp_path, fake_eos_mount, method, data):
    remote, calls = fake_eos_mount
    source = FsPath(tmp_path / 'source')
    source.write_bytes(data)
    target = remote / 'target'
    with pytest.warns(RuntimeWarning, match='mounted view'):
        mv(source, target, method=method)
    assert not source.exists()
    assert not Path(target).exists()
    assert (tmp_path / 'eos-server/user/target').read_bytes() == data
    assert len(calls) == 1
    assert io._exists(target, method)


@pytest.mark.parametrize('fake_eos_mount', [True], indirect=True)
@pytest.mark.parametrize('failure', ['missing', 'wrong-size', 'nonzero-exit'])
def test_server_verification_failure_preserves_source(tmp_path, fake_eos_mount,
                                                       monkeypatch, failure):
    remote, _ = fake_eos_mount
    source = FsPath(tmp_path / 'source')
    source.write_text('correct contents')
    target = remote / 'target'
    # Even a positive mounted lookup must not mask missing server data.
    Path(target).write_text('old mounted data')
    server = tmp_path / 'eos-server/user/target'

    def fail(command, **kwargs):
        if failure == 'wrong-size':
            server.write_text('x')
        elif failure == 'nonzero-exit':
            server.write_text('correct contents')
        return CompletedProcess(command, int(failure == 'nonzero-exit'), b'', b'failed')

    monkeypatch.setattr(io, 'run', fail)
    with pytest.raises(OSError):
        mv(source, target, method='xrdcp')
    assert source.read_text() == 'correct contents'


@pytest.mark.parametrize('fake_eos_mount', [True], indirect=True)
def test_recursive_move_with_stale_source_listing(tmp_path, fake_eos_mount):
    remote, calls = fake_eos_mount
    source = remote / 'tree'
    Path(source).mkdir()
    server = tmp_path / 'eos-server/user/tree'
    (server / 'nested').mkdir(parents=True)
    (server / 'nested' / 'data').write_text('new data')
    (server / '.hidden').write_text('hidden data')
    (server / 'empty').mkdir()
    destination = tmp_path / 'destination'
    mv(source, destination, method='xrdcp')
    assert not server.exists()
    assert (destination / 'nested/data').read_text() == 'new data'
    assert (destination / '.hidden').read_text() == 'hidden data'
    assert (destination / 'empty').is_dir()
    assert len(calls) == 2  # A stale native manifest selects the server walk.


@pytest.mark.parametrize('fake_eos_mount', [True], indirect=True)
def test_stale_mount_is_not_recursive_move_fallback(tmp_path, fake_eos_mount, monkeypatch):
    remote, _ = fake_eos_mount
    source = remote / 'tree'
    Path(source).mkdir()
    server = tmp_path / 'eos-server/user/tree'
    server.mkdir()
    (server / 'data').write_text('keep me')
    monkeypatch.setattr(io, 'run', lambda *a, **k: CompletedProcess(a[0], 1, b'', b'failed'))
    with pytest.raises(OSError, match='stale EOS mount'):
        mv(source, tmp_path / 'destination')
    assert (server / 'data').read_text() == 'keep me'


@pytest.mark.parametrize('fake_eos_mount', [True], indirect=True)
def test_xrdfs_verifies_upload_without_eos_client(tmp_path, fake_eos_mount, monkeypatch):
    remote, calls = fake_eos_mount
    monkeypatch.setitem(eos_methods.__dict__, '_eoscmd_installed', False)
    monkeypatch.setitem(fs_methods.__dict__, '_xrdfs_installed', True)
    server = tmp_path / 'eos-server'

    def xrdfs(command, **kwargs):
        assert command[:3] == ['xrdfs', remote.mgm, 'stat']
        path = server / command[-1].removeprefix('/eos/')
        if not path.exists():
            return CompletedProcess(command, 1, b'', b'[3011] No such file or directory')
        flags = 2 if path.is_dir() else 16
        output = f'Size: {path.stat().st_size}\nFlags: {flags}\n'.encode()
        return CompletedProcess(command, 0, output, b'')

    monkeypatch.setattr(fs_methods, 'run', xrdfs)
    source = FsPath(tmp_path / 'source')
    source.write_text('data')
    with pytest.warns(RuntimeWarning, match='mounted view'):
        cp(source, remote / 'target', method='xrdcp')
    assert (server / 'user/target').read_text() == 'data'
    assert not Path(remote / 'target').exists()
    assert len(calls) == 1


@pytest.mark.parametrize('fake_eos_mount', [True], indirect=True)
def test_read_only_eos_refresh_on_cache_mismatch(tmp_path, fake_eos_mount, monkeypatch):
    remote, calls = fake_eos_mount
    source = FsPath(tmp_path / 'source')
    source.write_text('new data')
    target = remote / 'target'
    refreshes = []

    native_getxattr = getattr(os, 'getxattr', None)

    def getxattr(path, attr, **kwargs):
        # shutil.copy2 also calls os.getxattr on Linux (e.g. SELinux labels).
        # Intercept only the simulated EOS refresh, not ordinary attributes.
        if attr != 'eos.ttime' or Path(path) != Path(remote):
            if native_getxattr is None:
                raise OSError('Extended attributes are not supported.')
            return native_getxattr(path, attr, **kwargs)
        refreshes.append(attr)
        # Simulate a FUSE metadata refresh making the new server file visible.
        shutil.copyfile(tmp_path / 'eos-server/user/target', Path(target))
        return b'123.0'

    if hasattr(os, 'setxattr'):
        try:
            os.setxattr(source, 'user.xcoll_test', b'test')
        except OSError:
            pass  # The local test filesystem may not support xattrs.
    monkeypatch.setattr(os, 'getxattr', getxattr, raising=False)
    cp(source, target, method='xrdcp')
    assert Path(target).read_text() == 'new data'
    assert len(calls) == len(refreshes) == 1
