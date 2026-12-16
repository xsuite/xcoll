# copyright ############################### #
# This file is part of the Xaux Package.    #
# Copyright (c) CERN, 2024.                 #
# ######################################### #

import os, sys
import re
import stat
from pathlib import Path, PurePosixPath, PureWindowsPath

from .fs import FsPath, _non_strict_resolve
from . import eos_methods, fs_methods
from .eos_methods import _eos_path, _eos_exists, _eos_stat, _eos_lstat, _eos_is_file, \
                         _eos_is_dir, _eos_is_symlink, _eos_touch, _eos_symlink_to, \
                         _eos_unlink, _eos_mkdir, _eos_rmdir, _eos_rmtree, _eos_size

# Note: /eos itself is not on EOS (it is a mountpoint on the local disk)
def _on_eos(*args):
    if args and isinstance(args[0], str) and args[0].startswith('root:'):
        if args[0].startswith('root://eos'):
            return True
        raise ValueError(f"Unknown EosPath specification {args}.")
    parent = _non_strict_resolve(Path(*args).expanduser().absolute().parent)
    return parent == _eos_path or _eos_path in parent.parents

def _parse_instance(eos_instance):
    if eos_instance.lower() == 'home':
        return 'user'
    return eos_instance.lower()

def _parse_mgm(value):
    """Parse an EOS MGM URL, preserving the required double slash."""
    from .eos_methods import EOS_CELL
    if not isinstance(value, str):
        raise ValueError("The variable `_eos_mgm` should be a string.")
    match = re.fullmatch(r'root://eos([^./]+)\.([^/]+)(?://(.*))?', value)
    if match is None:
        raise ValueError(f"Invalid EosPath specification: {value}. "
                         "Expected root://eosINSTANCE.CELL//eos/INSTANCE/...")
    instance, cell, path = match.groups()
    if cell.lower() != EOS_CELL.lower():
        raise ValueError(f"This instance is on the cell {cell}, but the code "
                         f"is configured for cell {EOS_CELL}.")
    instance = _parse_instance(instance)
    return f'root://eos{instance}.{cell.lower()}', instance, ('/' + path if path else None)


class EosPath(FsPath, Path):
    """Path subclass for EOS paths.

    Instantiating an FsPath should call this class.
    """
    __slots__ = ('mgm', 'eos_instance', 'eos_path', 'eos_path_full', '_init_args')


    @classmethod
    def _new(cls, *args, _eos_checked=False):
        if cls is EosPath:
            cls = EosWindowsPath if os.name == 'nt' else EosPosixPath
        with cls._in_constructor():
            try:
                self = cls._from_parts(args)
            except AttributeError:
                self = Path.__new__(cls, *args)
        with cls._in_constructor(_force=True):
            if not _eos_checked and not _on_eos(*args):
                raise ValueError("The path is not on EOS.")
        return self

    def __new__(cls, *args, _eos_checked=False, _eos_mgm=None):
        if len(args) == 0:
            args = ('.',)
        if isinstance(args[0], str) \
        and args[0].startswith('root:'):
            if len(args) > 1:
                raise ValueError("When specifying the instance `root://eos...` "
                               + "in the path, the latter has to be given as "
                               + "one complete string.")
            mgm, eos_instance, eos_path = _parse_mgm(args[0])
            if eos_path is None:
                raise ValueError("Incomplete MGM path (only MGM instance was given).")
            self = cls._new(eos_path, _eos_checked=_eos_checked)
            self.eos_instance = eos_instance # Temporary (verified in _set_eos_path in init)
            if sys.version_info >= (3, 12):
                self._init_args = [eos_path]
            if _eos_mgm is not None and mgm != _parse_mgm(_eos_mgm)[0]:
                raise ValueError(f"The specified MGM {_eos_mgm} does not match "
                               + f"the resolved one {mgm}.")
            self.mgm = mgm
        else:
            self = cls._new(*args, _eos_checked=_eos_checked)
            if sys.version_info >= (3, 12):
                self._init_args = args
            if _eos_mgm is not None:
                mgm, eos_instance, _ = _parse_mgm(_eos_mgm)
                self.eos_instance = eos_instance # Temporary (verified in _set_eos_path in init)
                self.mgm = mgm
            else:
                self.eos_instance = None
                self.mgm = None
        return self

    def __init__(self, *args, **kwargs):
        with self.__class__._in_constructor():
            if sys.version_info >= (3, 12):
                Path.__init__(self, *self._init_args)
            else:
                Path.__init__(self)
        if self.eos_instance is None:
            self._set_eos_path()
        else:
            self._set_eos_path(_eos_instance=self.eos_instance)
        if self.mgm is None:
            from .eos_methods import EOS_CELL
            self.mgm = f'root://eos{self.eos_instance}.{EOS_CELL.lower()}'
        self.eos_path_full = f'{self.mgm}/{self.eos_path}'

    def _set_eos_path(self, _eos_instance=None):
        # Resolve only the parent: the final symlink is an object in its own
        # filesystem. Preserve namespace aliases such as home-i04 and user-s.
        with self.__class__._in_constructor(_force=True):
            path = Path(self).expanduser()
            parent = _non_strict_resolve(path.parent)
        # '..' is navigation, not a final symlink to preserve. Resolve it
        # after the parent (which may itself be a symlink). EOS server paths
        # must not contain an unresolved parent component.
        canonical = parent.parent if path.name == '..' else parent / path.name
        parts = canonical.relative_to(_eos_path).parts
        if not parts:
            raise ValueError("Malformed EosPath.")
        instance_parts = parts[0].split('-')
        eos_instance = _parse_instance(instance_parts[0])
        if _eos_instance is not None and eos_instance != _eos_instance:
            raise ValueError(f"This path is on the EOS instance {eos_instance}, "
                             f"however, the MGM specified it as {_eos_instance}.")
        if len(instance_parts) > 2:
            raise ValueError(f"EOS instance {parts[0]} has more than one dash.")
        suffix = instance_parts[1:]
        letter = suffix if suffix and len(suffix[0]) == 1 else []
        self.eos_path = '/'.join(['', 'eos', eos_instance, *letter, *parts[1:]])
        self.eos_instance = eos_instance

    # Overwrite Path methods
    # ======================
    def _test_type(self, test, *, follow_symlinks=True):
        path = self.expanduser()
        if eos_methods._use_xrdfs(path):
            if not follow_symlinks:
                raise NotImplementedError("XRootD metadata cannot test a symlink itself.")
            info = fs_methods._xrdfs_stat(path)
            if info is None:
                return False
            return (test is _eos_exists or (test is _eos_is_dir and stat.S_ISDIR(info[0]))
                    or (test is _eos_is_file and stat.S_ISREG(info[0])))
        if follow_symlinks and _eos_is_symlink(path):
            # Remote-only symlink resolution is not supported by pathlib.
            if not Path(path).is_symlink():
                raise OSError(f"Cannot resolve unmounted EOS symlink {path}")
            resolved = self.resolve()
            if Path(resolved) == Path(path).absolute():
                return False
            return test(resolved) if isinstance(resolved, EosPath) else {
                _eos_exists: resolved.exists,
                _eos_is_file: resolved.is_file,
                _eos_is_dir: resolved.is_dir,
            }[test]()
        return test(path)

    def exists(self, *, follow_symlinks=True):
        return self._test_type(_eos_exists, follow_symlinks=follow_symlinks)

    def is_file(self, *, follow_symlinks=True):
        return self._test_type(_eos_is_file, follow_symlinks=follow_symlinks)

    def is_dir(self, *, follow_symlinks=True):
        return self._test_type(_eos_is_dir, follow_symlinks=follow_symlinks)

    def is_symlink(self, *args, **kwargs):
        return _eos_is_symlink(self.expanduser(), *args, **kwargs)

    def stat(self, *args, **kwargs):
        return _eos_stat(self.expanduser(), *args, **kwargs)

    def lstat(self, *args, **kwargs):
        return _eos_lstat(self.expanduser(), *args, **kwargs)

    def touch(self, *args, **kwargs):
        return _eos_touch(self.expanduser(), *args, **kwargs)

    def unlink(self, *args, **kwargs):
        return _eos_unlink(self.expanduser(), *args, **kwargs)

    def mkdir(self, *args, **kwargs):
        return _eos_mkdir(self.expanduser(), *args, **kwargs)

    def rmdir(self, *args, **kwargs):
        return _eos_rmdir(self.expanduser(), *args, **kwargs)

    def as_posix(self, *args, **kwargs):
        if hasattr(self, 'eos_path'):
            return self.eos_path
        return Path.as_posix(self, *args, **kwargs)

    # def glob(self, *args, **kwargs):
    #     raise NotImplementedError

    # def rglob(self, *args, **kwargs):
    #     raise NotImplementedError


    # Overwrite FsPath methods
    # ======================

    def symlink_to(self, target, target_is_directory=False, **kwargs):
        target = FsPath(target)
        return _eos_symlink_to(self.expanduser(), FsPath, target.expanduser(), target_is_directory=target_is_directory, **kwargs)

    def rmtree(self, *args, **kwargs):
        return _eos_rmtree(self.expanduser(), FsPath, *args, **kwargs)

    def size(self, *args, **kwargs):
        return _eos_size(self.expanduser(), FsPath, *args, **kwargs)


class EosPosixPath(EosPath, PurePosixPath):
    """EosPath subclass for EOS paths on non-Windows systems.

    On a POSIX system, instantiating an FsPath or an EosPath
    should return this object.
    """
    __slots__ = ()

    if os.name == 'nt':
        def __new__(cls, *args, **kwargs):
            raise OSError(
                f"Cannot instantiate {cls.__name__!r} on your system")


class EosWindowsPath(EosPath, PureWindowsPath):
    """EosPath subclass for EOS paths on Windows systems.

    This is currently not supported.
    """
    __slots__ = ()

    def __init__(self, *args, **kwargs):
        raise NotImplementedError(
            "Windows currently not supported by EosPath.")

    if os.name != 'nt':
        def __new__(cls, *args, **kwargs):
            raise OSError(
                f"Cannot instantiate {cls.__name__!r} on your system")
