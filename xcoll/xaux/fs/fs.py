# copyright ############################### #
# This file is part of the Xaux Package.    #
# Copyright (c) CERN, 2024.                 #
# ######################################### #

import os, sys
from contextvars import ContextVar
from shutil import rmtree
from contextlib import contextmanager
from pathlib import Path, PurePosixPath, PureWindowsPath


# A context-local flag, never a temporary mutation of a class.
_constructor_mode = ContextVar("fspath_constructor_mode", default=None)


def _non_strict_resolve(path, _as_posix=False):
    # This function is resolving without strict=True as this
    # might lead to infinite loops in case of broken links.
    if not isinstance(path, Path):
        path = Path(path)
    cls = path.__class__
    path = path.expanduser().as_posix()
    try:
        path = os.path.realpath(path, strict=False)
    except TypeError:
        path = os.path.realpath(path)
    if _as_posix:
        return path
    else:
        return cls(path)


class FsPath:
    """Construct a pathlib-compatible local, AFS or EOS path.

    Backend selection uses the resolved parent, not the final component, so
    a symbolic link belongs to the filesystem that stores the link itself.
    Joining paths can therefore change the concrete class. Equality and
    hashing have pathlib's lexical semantics; use resolve() or samefile()
    explicitly when comparing filesystem objects. EOS URLs are normalised
    to EOS namespace paths; direct file I/O requires a mounted filesystem.
    """
    __slots__ = ()
    __hash__ = Path.__hash__

    def __new__(cls, *args):
        from .eos import EosPath, _on_eos
        from .afs import AfsPath, _on_afs
        if len(args) == 0:
            args = ('.',)
        if _on_eos(*args):
            return EosPath.__new__(EosPath, *args, _eos_checked=True)
        elif _on_afs(*args):
            return AfsPath.__new__(AfsPath, *args, _afs_checked=True)
        else:
            return LocalPath.__new__(LocalPath, *args)

    # FsPath is not a subclass of Path. We get the instance methods
    # from Path via the derived classes (EosPath etc), but we have to
    # define the public class methods manually.

    @classmethod
    def cwd(cls):
        return cls(Path.cwd())

    @classmethod
    def home(cls):
        return cls(Path.home())


    # PurePath methods
    # ================

    @classmethod
    @contextmanager
    def _in_constructor(cls, _force=False):
        token = _constructor_mode.set('path' if _force else 'same')
        try:
            yield
        finally:
            _constructor_mode.reset(token)

    if sys.version_info >= (3, 12):
        def with_segments(self, *pathsegments):
            mode = _constructor_mode.get()
            if mode == 'path':
                return Path(*pathsegments)
            if mode == 'same':
                return type(self)(*pathsegments)
            return FsPath(*pathsegments)
    else:
        @classmethod
        def _from_parts(cls, args):
            path = super(Path, cls)._from_parts(args)
            mode = _constructor_mode.get()
            if mode == 'path':
                return Path(path)
            if mode == 'same':
                return path
            return FsPath(path)

        @classmethod
        def _from_parsed_parts(cls, *args):
            path = super(Path, cls)._from_parsed_parts(*args)
            mode = _constructor_mode.get()
            if mode == 'path':
                return Path(path)
            if mode == 'same':
                return path
            return FsPath(path)


    # Overwrite Path methods
    # ======================

    def resolve(self, strict=False):
        """Resolve symlinks and return the corresponding filesystem class.

        Without an EOS mount, the namespace can be normalised but remote
        symlinks cannot be resolved by pathlib. Strict resolution requires
        an accessible mounted path.
        """
        path = Path(self).expanduser().resolve(strict=strict)
        return FsPath(path)

    def exists(self, *, follow_symlinks=True):
        """Return whether the path exists; optionally test the link itself."""
        path = Path(self).expanduser()
        try:
            if not follow_symlinks:
                path.lstat()
                return True
            if path.is_symlink():
                from .eos import EosPath
                resolved = FsPath(os.path.realpath(path))
                if isinstance(resolved, EosPath):
                    return resolved.exists()
            path.stat()
            return True
        except (FileNotFoundError, NotADirectoryError):
            return False
        except OSError as err:
            import errno
            if err.errno == errno.ELOOP:
                return False
            raise

    def is_file(self, *, follow_symlinks=True):
        """Return whether this path refers to a regular file."""
        import stat
        try:
            return stat.S_ISREG(os.stat(Path(self).expanduser(),
                                        follow_symlinks=follow_symlinks).st_mode)
        except (FileNotFoundError, NotADirectoryError):
            return False
        except OSError as err:
            import errno
            if err.errno == errno.ELOOP:
                return False
            raise

    def is_dir(self, *, follow_symlinks=True):
        """Return whether this path refers to a directory."""
        import stat
        try:
            return stat.S_ISDIR(os.stat(Path(self).expanduser(),
                                        follow_symlinks=follow_symlinks).st_mode)
        except (FileNotFoundError, NotADirectoryError):
            return False
        except OSError as err:
            import errno
            if err.errno == errno.ELOOP:
                return False
            raise

    def is_symlink(self):
        return Path(self).expanduser().is_symlink()

    def symlink_to(self, target, target_is_directory=False, **kwargs):
        """Create a symbolic link without resolving or replacing its name."""
        return Path(self).expanduser().symlink_to(
            Path(FsPath(target)).expanduser(), target_is_directory=target_is_directory)

    def unlink(self, missing_ok=False, **kwargs):
        try:
            Path(self).expanduser().unlink(missing_ok=missing_ok)
        except IsADirectoryError as err:
            raise IsADirectoryError(f"{self} is a directory.") from err

    def rmdir(self, *args, **kwargs):
        try:
            Path(self).expanduser().rmdir()
        except NotADirectoryError as err:
            raise NotADirectoryError(f"{self} is not a directory.") from err


    # New methods
    # ===========

    def getfid(self):
        """Return the inode number, or -1 if the file is absent."""
        try:
            return Path(self).expanduser().lstat().st_ino
        except FileNotFoundError:
            return -1

    def flush(self):
        """Request a flush of an existing mounted file without modifying it.

        This is not a distributed cache-coherency or locking primitive.
        """
        fd = os.open(Path(self).expanduser(), os.O_RDONLY)
        try:
            os.fsync(fd)
        finally:
            os.close(fd)

    def lexists(self, *args, **kwargs):
        """Return True for existing paths, including broken symbolic links."""
        return self.is_symlink(*args, **kwargs) or self.exists(*args, **kwargs)

    def is_broken_symlink(self, *args, **kwargs):
        """Return whether the link exists but its target does not."""
        return self.is_symlink(*args, **kwargs) and not self.exists(*args, **kwargs)

    def rmtree(self, *args, **kwargs):
        """Delete a directory tree, never the target of a symbolic link."""
        if self.is_symlink() or not self.is_dir():
            raise NotADirectoryError(f"{self} is not a directory.")
        return rmtree(Path(self).expanduser(), *args, **kwargs)

    def copy_to(self, dst, recursive=None, *args, **kwargs):
        """Copy to dst using cp(); directory copies recurse by default."""
        from .io import cp, _is_dir
        if recursive is None:
            recursive = _is_dir(self.expanduser().absolute(), kwargs.get('method'),
                                follow_symlinks=kwargs.get('follow_symlinks', True))
        return cp(self, dst, *args, recursive=recursive, **kwargs)

    def move_to(self, dst, *args, **kwargs):
        """Move to dst using mv(); preserve the source on copy failure."""
        from .io import mv
        return mv(self, dst, *args, **kwargs)

    def size(self, *args, **kwargs):
        """Return the size reported by the filesystem, in bytes."""
        return self.expanduser().stat(*args, **kwargs).st_size


# To give regular Path objects the same functionality as FsPath objects
class LocalPath(FsPath, Path):
    """Path subclass for local paths.

    Instantiating an FsPath should call this class.
    """

    def __new__(cls, *args):
        if cls is LocalPath:
            cls = LocalWindowsPath if os.name == 'nt' else LocalPosixPath
        with cls._in_constructor():
            try:
                self = cls._from_parts(args)
            except AttributeError:
                self = Path.__new__(cls, *args)
        return self

    def __init__(self, *args):
        with self.__class__._in_constructor():
            if sys.version_info >= (3, 12):
                Path.__init__(self, *args)
            else:
                Path.__init__(self)


class LocalPosixPath(LocalPath, PurePosixPath):
    """LocalPath subclass for local paths on non-Windows systems.

    On a POSIX system, instantiating an FsPath or a LocalPath
    should return this object.
    """
    __slots__ = ()

    if os.name == 'nt':
        def __new__(cls, *args, **kwargs):
            raise OSError(
                f"Cannot instantiate {cls.__name__!r} on your system")


class LocalWindowsPath(LocalPath, PureWindowsPath):
    """LocalPath subclass for local paths on Windows systems.

    On a Windows system, instantiating an FsPath or a LocalPath
    should return this object.
    """
    __slots__ = ()

    if os.name != 'nt':
        def __new__(cls, *args, **kwargs):
            raise OSError(
                f"Cannot instantiate {cls.__name__!r} on your system")
