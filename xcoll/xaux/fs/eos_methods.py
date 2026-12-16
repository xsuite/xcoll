# copyright ############################### #
# This file is part of the Xaux Package.    #
# Copyright (c) CERN, 2024.                 #
# ######################################### #

import os
import sys
import stat
from subprocess import run, PIPE, SubprocessError
from pathlib import Path
from functools import cache
import re
import errno
import warnings

from .fs_methods import make_stat_result, size_expand
from . import fs_methods

EOS_CELL = 'cern.ch'
default_eos_instance = 'public'

_eos_path = Path(os.path.realpath('/eos'))

_module = sys.modules[__name__]


@cache
def _get_eos_version():
    """Probe the EOS client lazily, including clients returning status 255."""
    if not _module._eoscmd_installed:
        return -1, -1
    try:
        cmd = run(['eos', '--version'], stdout=PIPE, stderr=PIPE, timeout=10)
    except (OSError, SubprocessError):
        return -1, -1
    if cmd.returncode not in (0, 255):
        return -1, -1
    output = (cmd.stdout + b'\n' + cmd.stderr).decode('utf-8', errors='replace')
    match = re.search(r'\b(\d+)\.(\d+)\.(\d+)\b', output)
    if match is None:
        return -1, -1
    major, minor, patch = map(int, match.groups())
    return match.group(0), major * 1000000 + minor * 1000 + patch


@cache
def _get_eos_find_arg(cell, instance):
    """Older clients have find; newer clients can require oldfind (EOS 5.2)."""
    if not _module._eoscmd_installed:
        return 'find'
    env = {**os.environ, 'EOS_MGM_URL': f'root://eos{instance}.{cell}'}
    try:
        cmd = run(['eos', 'oldfind'], stdout=PIPE, stderr=PIPE, env=env, timeout=10)
    except (OSError, SubprocessError):
        return 'find'
    return 'oldfind' if cmd.returncode != 255 else 'find'


def __getattr__(name):
    if name == '_eos_mounted':
        return fs_methods._mount_available(_eos_path)
    if name == '_eoscmd_installed':
        return fs_methods._command_available('eos')
    if name == '_xrdcp_installed':
        return fs_methods._xrdcp_installed
    if name == 'eos_accessible':
        return (_module._eos_mounted or _module._eoscmd_installed
                or _module._xrdcp_installed or fs_methods._xrdfs_installed)
    if name == '_eos_version':
        return _get_eos_version()[0]
    if name == '_eos_version_int':
        return _get_eos_version()[1]
    if name == '_eos_arg_for_find':
        return _get_eos_find_arg(EOS_CELL, default_eos_instance)
    raise AttributeError(name)


def _mounted(path):
    return _module._eos_mounted and fs_methods._namespace_mounted(path, _eos_path)


def _use_xrdfs(path):
    """Target metadata is available via XRootD even without eos or a mount."""
    from . import _skip_eos_software, _force_eoscmd
    return (not _skip_eos_software and not _force_eoscmd
            and not _module._eoscmd_installed and not _mounted(path)
            and fs_methods._xrdfs_installed)


def _assert_eos_accessible(mess=None):
    if not _module.eos_accessible:
        mess = f" {mess}" if mess is not None else ''
        raise OSError(f"EOS is not installed on your system.{mess}")


def _run_eos(eos_cmds, mgm, _force=False, **kwargs):
    """Run EOS CLI, reporting failures separately from missing files."""
    from . import _skip_eos_software, _force_eoscmd
    # Try to run the eos command. Returns a bool success and the stdout.
    if not _skip_eos_software and _module._eoscmd_installed:
        _false_if_stderr_contains = kwargs.pop('_false_if_stderr_contains', None)
        stderr = f"Failed {' '.join(eos_cmds)}.\n"
        eos_env = {**os.environ, 'EOS_MGM_URL': mgm}
        try:
            cmd = run(eos_cmds, stdout=PIPE, stderr=PIPE, env=eos_env)
        except Exception as e:
            stderr += repr(e)
            if _module._eos_mounted and not _force_eoscmd and eos_cmds[1] in ('stat', 'fileinfo'):
                # We can retry with local FS
                warnings.warn(stderr, RuntimeWarning)
                return False, ''
            else:
                raise OSError(stderr)
        if cmd.returncode == 0:
            stdout = cmd.stdout.decode('UTF-8').strip()
            return True, stdout
        else:
            error = (cmd.stderr or cmd.stdout).decode('UTF-8', errors='replace').strip()
            stderr += error
            lower = error.lower()
            if any(word in lower for word in ('permission denied', 'not authorized',
                                               'not authorised', 'authentication',
                                               'operation not permitted')):
                raise PermissionError(errno.EACCES, stderr)
            if _false_if_stderr_contains is not None:
                # EOS 5.5.8 can append the requested namespace path to
                # "failed to stat". Match that path exactly, without accepting
                # other qualifiers such as a connection or permission failure.
                legacy_missing = False
                if eos_cmds[1] == 'stat':
                    prefix = re.match(r'(?:error:\s*)?failed to stat', error,
                                      flags=re.IGNORECASE)
                    if prefix is not None:
                        suffix = error[prefix.end():]
                        requested = ' ' + eos_cmds[-1]
                        legacy_missing = suffix in ('', '.', '!', requested,
                                                    requested + '.', requested + '!')
                if _false_if_stderr_contains.lower() in lower or legacy_missing:
                    return True, False
            if _module._eos_mounted and not _force_eoscmd and eos_cmds[1] in ('stat', 'fileinfo'):
                # We can retry with local FS
                warnings.warn(stderr, RuntimeWarning)
                return False, ''
            else:
                raise OSError(stderr)
    elif _force or _force_eoscmd or not _module._eos_mounted:
        raise OSError("The command `eos` or an EOS mount is required for this operation.")
    else:
        return False, None


def is_egroup_member(egroup, verbose=False):
    success, result = _run_eos(['eos', 'member', egroup], _force=True,
                               mgm=f'root://eos{default_eos_instance}.{EOS_CELL}')
    out = result.split()
    is_member = [f.split('=')[1] for f in out if f.startswith('member=')][0] == 'true'
    if verbose:
        mem = 'a' if is_member else 'not a'
        usr = [f.split('=')[1] for f in out if f.startswith('user=')][0]
        egr = [f.split('=')[1] for f in out if f.startswith('egroup=')][0]
        lft = [f.split('=')[1] for f in out if f.startswith('lifetime=')][0]
        print(f"User {usr} is {mem} member of e-group {egr} (lifetime {lft}).")
    return is_member


# Overwrite Path methods
# ======================

def _get_type(path, *args, **kwargs):
    success, result = _run_eos(['eos', 'stat', path.eos_path], mgm=path.mgm,
                        _false_if_stderr_contains='No such file or directory', **kwargs)
    if success:
        if not result:
            raise FileNotFoundError
        if result.endswith(' regular file'):
            parts = result.split()
            size = int(parts[parts.index('Size:')+1])
            return stat.S_IFREG, size
        elif result.endswith(' directory'):
            return stat.S_IFDIR, None
        elif result.endswith(' symbolic link'):
            return stat.S_IFLNK, None
        else:
            raise NotImplementedError(f"File type not known. Output:\n{result}")
    return None, None

def _eos_exists(path, *args, **kwargs):
    _assert_eos_accessible("Cannot stat EOS paths.")
    try:
        ftype, _ = _get_type(path, *args, **kwargs)
    except FileNotFoundError:
        return False
    if ftype is not None:
        return True
    return Path(path).exists()

def _eos_is_file(path, *args, **kwargs):
    _assert_eos_accessible("Cannot stat EOS paths.")
    try:
        ftype, _ = _get_type(path, *args, **kwargs)
    except FileNotFoundError:
        return False
    if ftype is not None:
        return ftype == stat.S_IFREG
    return Path(path).is_file()

def _eos_is_dir(path, *args, **kwargs):
    _assert_eos_accessible("Cannot stat EOS paths.")
    try:
        ftype, _ = _get_type(path, *args, **kwargs)
    except FileNotFoundError:
        return False
    if ftype is not None:
        return ftype == stat.S_IFDIR
    return Path(path).is_dir()

def _eos_is_symlink(path, *args, **kwargs):
    _assert_eos_accessible("Cannot stat EOS paths.")
    if _use_xrdfs(path):
        raise NotImplementedError("XRootD metadata cannot distinguish symlinks.")
    try:
        ftype, _ = _get_type(path, *args, **kwargs)
    except FileNotFoundError:
        return False
    if ftype is not None:
        return ftype == stat.S_IFLNK
    return Path(path).is_symlink()


def _parse_fileinfo(fileinfo, ftype=None, st_size=None):
    data = fileinfo.split()
    stat_dict = {}
    # Get the file type and permissions
    if 'Flags:' in data:
        st_mode = int(data[data.index('Flags:')+1], base=8)
    else:
        st_mode = 0
    if ftype is None:
        ftype = st_mode & 0o770000  # mask to get file type bits
        if ftype == 0:              # parse manually from text
            if data[0] == 'Directory:':
                ftype = stat.S_IFDIR
            elif data[0] == 'File:':
                ftype = stat.S_IFREG
            else:
                raise NotImplementedError(f"Unknown file type {data[0]}.")
    else:
        if st_mode & 0o770000 == 0: # check that it doesn't exist yet in the flags
            st_mode += ftype
        elif ftype != st_mode & 0o770000:
            raise ValueError(f"Provided file type {ftype} and the bit in the flags "
                          + f"{st_mode & 0o770000} do not match!")
    stat_dict['st_mode'] = st_mode | ftype
    # Get the size if file or if provided
    if st_size is not None:
        stat_dict['st_size'] = st_size
    elif ftype == stat.S_IFREG and 'Size:' in data:
        stat_dict['st_size'] = size_expand(data[data.index('Size:')+1])
    # Get the other metadata
    if 'Modify:' in data:
        stat_dict['st_mtime'] = float(data[data.index('Timestamp:', data.index('Modify:'))+1])
        stat_dict['st_mtime_ns'] = int(1.e9*stat_dict['st_mtime'])
    if 'Change:' in data:
        stat_dict['st_ctime'] = float(data[data.index('Timestamp:', data.index('Change:'))+1])
        stat_dict['st_ctime_ns'] = int(1.e9*stat_dict['st_ctime'])
    if 'Access:' in data:
        stat_dict['st_atime'] = float(data[data.index('Timestamp:', data.index('Access:'))+1])
        stat_dict['st_atime_ns'] = int(1.e9*stat_dict['st_atime'])
    if 'Birth:' in data:
        stat_dict['st_birthtime'] = float(data[data.index('Timestamp:', data.index('Birth:'))+1])
        stat_dict['st_birthtime_ns'] = int(1.e9*stat_dict['st_birthtime'])
    if 'CUid:' in data:
        stat_dict['st_uid'] = int(data[data.index('CUid:')+1])
    if 'CGid:' in data:
        stat_dict['st_gid'] = int(data[data.index('CGid:')+1])
    if 'Blocksize:' in data:
        stat_dict['st_blksize'] = size_expand(data[data.index('Blocksize:')+1], binary=True)
    # TODO: Not set: st_ino, st_dev, st_nlink, st_flags, st_blocks, st_gen, st_rdev,
    #       st_fstype, st_rsize, st_creator, st_type, st_file_attributes, st_reparse_tag
    return make_stat_result(stat_dict)

def _eos_lstat(path, *args, **kwargs):
    _assert_eos_accessible("Cannot stat EOS paths.")
    if _use_xrdfs(path):
        raise NotImplementedError("XRootD metadata does not support lstat.")
    ftype, st_size = _get_type(path, *args, **kwargs)
    if ftype is None:
        return os.stat(os.fspath(path), follow_symlinks=False)
    elif ftype == stat.S_IFLNK:
        # Special treatment: do NOT follow link
        # Temporary solution: no way to retrieve other info currently
        return make_stat_result({'st_mode': ftype | 0o0777, 'st_size': st_size})
    else:
        success, result = _run_eos(['eos', 'fileinfo', path.eos_path], mgm=path.mgm,
                        _false_if_stderr_contains='No such file or directory', **kwargs)
        if not success:
            return os.stat(os.fspath(path), follow_symlinks=False)
        else:
            if not result:
                raise FileNotFoundError
            return _parse_fileinfo(result, ftype, st_size)

def _eos_stat(path, *args, follow_symlinks=True, **kwargs):
    _assert_eos_accessible("Cannot stat EOS paths.")
    if _use_xrdfs(path):
        if not follow_symlinks:
            raise NotImplementedError("XRootD metadata does not support lstat.")
        info = fs_methods._xrdfs_stat(path)
        if info is None:
            raise FileNotFoundError(errno.ENOENT, "No such file or directory", str(path))
        return make_stat_result({'st_mode': info[0], 'st_size': info[1]})
    # The command `eos fileinfo` automatically resolves symlinks
    if not follow_symlinks:
        return _eos_lstat(path, *args, **kwargs)
    success, result = _run_eos(['eos', 'fileinfo', path.eos_path], mgm=path.mgm,
                        _false_if_stderr_contains='No such file or directory', **kwargs)
    if not success:
        return os.stat(os.fspath(path), follow_symlinks=True)
    if not result:
        raise FileNotFoundError
    ftype, _ = _get_type(path, *args, **kwargs)
    return _parse_fileinfo(result, ftype)

def _eos_touch(path, mode=0o666, exist_ok=True, **kwargs):
    _assert_eos_accessible("Cannot touch EOS paths.")
    if _mounted(path) and (not exist_ok or mode != 0o666):
        return Path(path).touch(mode=mode, exist_ok=exist_ok)
    if not exist_ok or mode != 0o666:
        raise NotImplementedError("Exclusive touch or custom mode requires an EOS mount.")
    success, result = _run_eos(['eos', 'touch', path.eos_path], mgm=path.mgm, **kwargs)
    if success:
        return result
    return Path(path).touch(mode=mode, exist_ok=exist_ok)

def _eos_unlink(path, missing_ok=False, **kwargs):
    _assert_eos_accessible("Cannot unlink EOS paths.")
    if not path.is_symlink(**kwargs) and path.is_dir(**kwargs):
        raise IsADirectoryError(f"{path} is a directory.")
    if missing_ok and not path.lexists():
        return
    success, result = _run_eos(['eos', 'rm', path.eos_path], mgm=path.mgm, **kwargs)
    if success:
        return result
    return Path(path).unlink(missing_ok=missing_ok)

def _eos_mkdir(path, mode=0o777, parents=False, exist_ok=False, **kwargs):
    _assert_eos_accessible("Cannot rmdir EOS paths.")
    if _mounted(path) and (parents != exist_ok or mode != 0o777):
        return Path(path).mkdir(mode=mode, parents=parents, exist_ok=exist_ok)
    if parents != exist_ok or mode != 0o777:
        raise NotImplementedError("These mkdir options require an EOS mount.")
    opts = ['-p'] if parents else []
    success, result = _run_eos(['eos', 'mkdir', *opts, path.eos_path], mgm=path.mgm, **kwargs)
    if success:
        return result
    return Path(path).mkdir(mode=mode, parents=parents, exist_ok=exist_ok)

def _eos_rmdir(path, *args, **kwargs):
    _assert_eos_accessible("Cannot rmdir EOS paths.")
    if path.is_symlink(*args, **kwargs) or not path.is_dir(*args, **kwargs):
        raise NotADirectoryError(f"{path} is not a directory.")
    success, result = _run_eos(['eos', 'rmdir', path.eos_path], mgm=path.mgm, **kwargs)
    if success:
        return result
    return Path(path).rmdir()


# Overwrite FsPath methods
# ======================

def _eos_symlink_to(path, def_cls, target, target_is_directory=False, **kwargs):
    _assert_eos_accessible("Cannot create symlinks on EOS paths.")
    # EOS ln creates symbolic links by default (unlike the POSIX ln).
    # Do not use -f: an existing link must not be silently overwritten.
    success, result = _run_eos(['eos', 'ln', path.eos_path, str(target)],
                               mgm=path.mgm, **kwargs)
    if success:
        return result
    from . import FsPath
    return FsPath.symlink_to(path, target, target_is_directory)

def _eos_rmtree(path, def_cls, *args, **kwargs):
    _assert_eos_accessible("Cannot rmtree EOS paths.")
    if path.is_symlink() or not path.is_dir():
        raise NotADirectoryError(f"{path} is not a directory.")
    success, result = _run_eos(['eos', 'rm', '-r', path.eos_path], mgm=path.mgm, **kwargs)
    if success:
        return result
    return def_cls.rmtree(path, *args, **kwargs)

def _eos_size(path, def_cls, *args, **kwargs):
    _assert_eos_accessible("Cannot get size of EOS paths.")
    if _use_xrdfs(path):
        info = fs_methods._xrdfs_stat(path)
        return info[1] if info is not None and stat.S_ISREG(info[0]) else 0
    if not path.is_file():
        return 0
    success, result = _run_eos(['eos', 'stat', path.eos_path], mgm=path.mgm, **kwargs)
    if success:
        return int(result.split()[3])
    return def_cls.size(path, *args, **kwargs)
