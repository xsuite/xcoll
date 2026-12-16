# copyright ############################### #
# This file is part of the Xaux Package.    #
# Copyright (c) CERN, 2024.                 #
# ######################################### #

import os
import sys
import stat
from subprocess import run, PIPE, CalledProcessError
from pathlib import Path
from shutil import which
import warnings

from .fs_methods import make_stat_result, size_expand, _xrdcp_installed

EOS_CELL = 'cern.ch'
default_eos_instance = 'public'

_eos_path = Path(os.path.realpath('/eos'))

# Command discovery is intentionally passive. A tool on PATH does not
# imply valid credentials or an accessible server.
_eos_version = -1
_eos_version_int = -1
_eos_arg_for_find = 'find'
_eoscmd_installed = which('eos') is not None

try:
    _eos_mounted = _eos_path.is_dir()
except OSError:
    _eos_mounted = False
eos_accessible = _eos_mounted or _eoscmd_installed

def _assert_eos_accessible(mess=None):
    if not eos_accessible:
        mess = f" {mess}" if mess is not None else ''
        raise OSError(f"EOS is not installed on your system.{mess}")


def _run_eos(eos_cmds, mgm, _force=False, **kwargs):
    """Run EOS CLI, reporting failures separately from missing files."""
    from . import _skip_eos_software, _force_eoscmd, _force_xrdcp
    # Try to run the eos command. Returns a bool success and the stdout.
    if _eoscmd_installed and not _skip_eos_software:
        _false_if_stderr_contains = kwargs.pop('_false_if_stderr_contains', None)
        stderr = f"Failed {' '.join(eos_cmds)}.\n"
        eos_env = {**os.environ, 'EOS_MGM_URL': mgm}
        try:
            cmd = run(eos_cmds, stdout=PIPE, stderr=PIPE, env=eos_env)
        except Exception as e:
            stderr += repr(e)
            if _eos_mounted and not _force_eoscmd and eos_cmds[1] in ('stat', 'fileinfo'):
                # We can retry with local FS
                warnings.warn(stderr, RuntimeWarning)
                return False, ''
            else:
                raise OSError(stderr)
        if cmd.returncode == 0:
            stdout = cmd.stdout.decode('UTF-8').strip()
            return True, stdout
        else:
            stderr += cmd.stderr.decode('UTF-8').strip()
            if _false_if_stderr_contains is not None:
                if _false_if_stderr_contains.lower() in stderr.lower():
                    return True, False
            if _eos_mounted and not _force_eoscmd and eos_cmds[1] in ('stat', 'fileinfo'):
                # We can retry with local FS
                warnings.warn(stderr, RuntimeWarning)
                return False, ''
            else:
                raise OSError(stderr)
    elif _force or _force_eoscmd or not _eos_mounted:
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

if sys.version_info >= (3, 10):
    def _eos_lstat(path, *args, **kwargs):
        _assert_eos_accessible("Cannot stat EOS paths.")
        ftype, st_size = _get_type(path, *args, **kwargs)
        if ftype is None:
            return os.stat(path, follow_symlinks=False)
        elif ftype == stat.S_IFLNK:
            # Special treatment: do NOT follow link
            # Temporary solution: no way to retrieve other info currently
            return make_stat_result({'st_mode': ftype | 0o0777, 'st_size': st_size})
        else:
            success, result = _run_eos(['eos', 'fileinfo', path.eos_path], mgm=path.mgm,
                            _false_if_stderr_contains='No such file or directory', **kwargs)
            if not success:
                return os.stat(path, follow_symlinks=False)
            else:
                if not result:
                    raise FileNotFoundError
                return _parse_fileinfo(result, ftype, st_size)

    def _eos_stat(path, *args, follow_symlinks=True, **kwargs):
        _assert_eos_accessible("Cannot stat EOS paths.")
        # The command `eos fileinfo` automatically resolves symlinks
        if not follow_symlinks:
            return _eos_lstat(path, *args, **kwargs)
        success, result = _run_eos(['eos', 'fileinfo', path.eos_path], mgm=path.mgm,
                            _false_if_stderr_contains='No such file or directory', **kwargs)
        if not success:
            return os.stat(path, follow_symlinks=True)
        if not result:
            raise FileNotFoundError
        ftype, _ = _get_type(path, *args, **kwargs)
        return _parse_fileinfo(result, ftype)

else:
    def _eos_lstat(path, *args, **kwargs):
        _assert_eos_accessible("Cannot stat EOS paths.")
        ftype, st_size = _get_type(path, *args, **kwargs)
        if ftype is None:
            return os.lstat(path.as_posix())
        elif ftype == stat.S_IFLNK:
            # Special treatment: do NOT follow link
            # Temporary solution: no way to retrieve other info currently
            return make_stat_result({'st_mode': ftype | 0o0777, 'st_size': st_size})
        else:
            success, result = _run_eos(['eos', 'fileinfo', path.eos_path], mgm=path.mgm,
                            _false_if_stderr_contains='No such file or directory', **kwargs)
            if not success:
                return os.lstat(path.as_posix())
            else:
                if not result:
                    raise FileNotFoundError
                return _parse_fileinfo(result, ftype, st_size)

    def _eos_stat(path, *args, **kwargs):
        _assert_eos_accessible("Cannot stat EOS paths.")
        # The command `eos fileinfo` automatically resolves symlinks
        success, result = _run_eos(['eos', 'fileinfo', path.eos_path], mgm=path.mgm,
                            _false_if_stderr_contains='No such file or directory', **kwargs)
        if not success:
            return os.stat(path.as_posix())
        if not result:
            raise FileNotFoundError
        ftype, _ = _get_type(path, *args, **kwargs)
        return _parse_fileinfo(result, ftype)


def _eos_touch(path, mode=0o666, exist_ok=True, **kwargs):
    _assert_eos_accessible("Cannot touch EOS paths.")
    if _eos_mounted and (not exist_ok or mode != 0o666):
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
    if _eos_mounted and (parents != exist_ok or mode != 0o777):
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
    success, result = _run_eos(['eos', 'ln', '-s', path.eos_path, str(target)],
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
    if not path.is_file():
        return 0
    success, result = _run_eos(['eos', 'stat', path.eos_path], mgm=path.mgm, **kwargs)
    if success:
        return int(result.split()[3])
    return def_cls.size(path, *args, **kwargs)

