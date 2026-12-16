# copyright ############################### #
# This file is part of the Xaux Package.    #
# Copyright (c) CERN, 2024.                 #
# ######################################### #

import os, sys
import stat
from subprocess import run, PIPE
from pathlib import Path, PurePosixPath, PureWindowsPath

from .fs import FsPath, _non_strict_resolve
from . import fs_methods


# CERN uses /afs; non-standard mount points can be specified explicitly.
_afs_path = _non_strict_resolve(Path(os.environ.get('XCOLL_AFS_ROOT', '/afs')))
_module = sys.modules[__name__]


def __getattr__(name):
    if name == '_afs_mounted':
        return fs_methods._mount_available(_afs_path)
    if name == '_fs_installed':
        return fs_methods._command_available('fs')
    if name == '_xrdcp_installed':
        return fs_methods._xrdcp_installed
    if name == 'afs_accessible':
        # Potential access, not a credential check. Native operations still
        # require a mount; fs and XRootD support different operations.
        return (_module._afs_mounted or _module._xrdcp_installed
                or _module._fs_installed
                or (bool(os.environ.get('XCOLL_AFS_XROOTD_URL'))
                    and fs_methods._xrdfs_installed))
    raise AttributeError(name)


def _mounted(path):
    return _module._afs_mounted and fs_methods._namespace_mounted(path, _afs_path)


def _assert_fs_installed(mess=None):
    if not _module._fs_installed:
        mess = f" {mess}" if mess is not None else ''
        raise OSError(f"`fs` is not installed on your system.{mess}")

def _assert_afs_accessible(mess=None):
    if not _module.afs_accessible:
        mess = f" {mess}" if mess is not None else ''
        raise OSError(f"AFS is not installed on your system.{mess}")

# Note: /afs itself is not on AFS (it is a mountpoint on the local disk)
def _on_afs(*args):
    """Classify the resolved parent, keeping the final symlink unresolved."""
    parent = _non_strict_resolve(Path(*args).expanduser().absolute().parent)
    return parent == _afs_path or _afs_path in parent.parents


class AfsPath(FsPath, Path):
    """Path subclass for AFS paths.

    Instantiating an FsPath should call this class.
    """
    __slots__ = ('afs_cell')

    def __new__(cls, *args, _afs_checked=False):
        if cls is AfsPath:
            cls = AfsWindowsPath if os.name == 'nt' else AfsPosixPath
        with cls._in_constructor():
            try:
                self = cls._from_parts(args)
            except AttributeError:
                self = Path.__new__(cls, *args)
        with cls._in_constructor(_force=True):
            if not _afs_checked and not _on_afs(*args):
                raise ValueError("The path is not on AFS.")
        return self

    def __init__(self, *args):
        with self.__class__._in_constructor():
            if sys.version_info >= (3, 12):
                Path.__init__(self, *args)
            else:
                Path.__init__(self)
        with self.__class__._in_constructor(_force=True):
            parent = self.parent
        parent = _non_strict_resolve(parent)
        parts = (parent / self.name).relative_to(_afs_path).parts
        if not parts:
            raise ValueError("Malformed AfsPath.")
        self.afs_cell = parts[0].upper()

    # Overwrite Path methods
    # ======================

    def _test_type(self, test, *, follow_symlinks=True):
        _assert_afs_accessible("Cannot check AFS path metadata.")
        if _mounted(self):
            return test(self, follow_symlinks=follow_symlinks)
        from . import _skip_afs_software
        if (not _skip_afs_software and follow_symlinks
                and fs_methods._xrdfs_installed
                and fs_methods._xrootd_url(self) is not None):
            info = fs_methods._xrdfs_stat(self)
            if info is None:
                return False
            return (test is FsPath.exists or (test is FsPath.is_dir and stat.S_ISDIR(info[0]))
                    or (test is FsPath.is_file and stat.S_ISREG(info[0])))
        raise OSError(f"AFS mount or configured XRootD metadata access required for {self}.")

    def exists(self, *, follow_symlinks=True):
        return self._test_type(FsPath.exists, follow_symlinks=follow_symlinks)

    def is_file(self, *, follow_symlinks=True):
        return self._test_type(FsPath.is_file, follow_symlinks=follow_symlinks)

    def is_dir(self, *, follow_symlinks=True):
        return self._test_type(FsPath.is_dir, follow_symlinks=follow_symlinks)

    def touch(self, *args, **kwargs):
        _assert_afs_accessible("Cannot touch AFS paths.")
        return Path(self).expanduser().touch(*args, **kwargs)

    def symlink_to(self, *args, **kwargs):
        _assert_afs_accessible("Cannot create symlinks on AFS paths.")
        return FsPath.symlink_to(self, *args, **kwargs)

    def getfid(self):
        """Return the AFS file identifier, falling back to the mounted inode."""
        if _module._fs_installed:
            cmd = run(['fs', 'getfid', self.expanduser().as_posix()],
                      stdout=PIPE, stderr=PIPE)
            if cmd.returncode == 0:
                stdout = cmd.stdout.decode('UTF-8').strip()
                if "File" in stdout:
                    return stdout.split()[2][1:-1]
        return FsPath.getfid(self)

    def flush(self):
        """Ask AFS to flush its cached file, without touching its contents."""
        if _module._fs_installed:
            cmd = run(['fs', 'flush', self.expanduser().as_posix()],
                      stdout=PIPE, stderr=PIPE)
            if cmd.returncode == 0:
                return
        FsPath.flush(self)

    # New methods
    # ======================

    @property
    def acl(self):
        """Positive AFS access-control entries (directory-level permissions)."""
        _assert_fs_installed("Cannot get ACL of AFS paths.")
        cmd = run(['fs', 'la', self.expanduser().as_posix()],
                            stdout=PIPE, stderr=PIPE)
        if cmd.returncode == 0:
            acl = {}
            output = cmd.stdout.decode('UTF-8').strip()
            lines = output.split('\n')
            if FsPath(lines[0].split()[-2]).resolve() != self.resolve():
                raise OSError(f"Cannot interpret ACL output.\n{output}")
            negative = False
            for line in lines[1:]:
                if line.strip() == 'Normal rights:':
                    negative = False
                elif line.strip() == 'Negative rights:':
                    negative = True
                elif line.startswith(' '):
                    parts = line.split()
                    if len(parts) != 2:
                        raise OSError(f"Cannot interpret ACL output.\n{output}")
                    if not negative:
                        acl[parts[0]] = parts[1]
                elif line.strip():
                    raise OSError(f"Cannot interpret ACL output.\n{output}")
            return acl
        else:
            stderr = cmd.stderr.decode('UTF-8').strip().split('\n')
            raise OSError(f"Failed to retrieve ACL on {self}.\n{stderr}")

    @acl.setter
    def acl(self, val):
        _assert_fs_installed("Cannot set ACL of AFS paths.")
        if not isinstance(val, dict):
            raise ValueError("ACL has to be a dictionary of users and permissions.")
        for user, acl in val.items():
            if not isinstance(user, str):
                raise ValueError("User in ACL has to be a string.")
            if acl is not None and not isinstance(acl, str):
                raise ValueError("ACL has to be a string or `None`.")
        for user, acl in val.items():
            acl = acl or 'none'
            cmd = run(['fs', 'sa', self.expanduser().as_posix(), user, acl],
                                stdout=PIPE, stderr=PIPE)
            if cmd.returncode != 0:
                stderr = cmd.stderr.decode('UTF-8').strip().split('\n')
                raise OSError(f"Failed to set ACL to {acl} on {self} for user "
                                 + f"{user}.\n{stderr}")

    @acl.deleter
    def acl(self):
        raise NotImplementedError("Remove named AFS ACL entries explicitly.")


class AfsPosixPath(AfsPath, PurePosixPath):
    """AfsPath subclass for AFS paths on non-Windows systems.

    On a POSIX system, instantiating an FsPath or an AfsPath
    should return this object.
    """
    __slots__ = ()

    if os.name == 'nt':
        def __new__(cls, *args, **kwargs):
            raise OSError(
                f"Cannot instantiate {cls.__name__!r} on your system")


class AfsWindowsPath(AfsPath, PureWindowsPath):
    """AfsPath subclass for AFS paths on Windows systems.

    On a Windows system, instantiating an FsPath or an AfsPath
    should return this object.
    """
    __slots__ = ()

    if os.name != 'nt':
        def __new__(cls, *args, **kwargs):
            raise OSError(
                f"Cannot instantiate {cls.__name__!r} on your system")


