# copyright ############################### #
# This file is part of the Xaux Package.    #
# Copyright (c) CERN, 2024.                 #
# ######################################### #

"""Copy and move files across local, AFS and EOS filesystems.

Mounted transfers use the native Python filesystem API. Remote transfers
use xrdcp or the EOS client when available. Failed operations raise; a move
never removes sources unless every copy reported success. A multi-file move
is not an atomic transaction.
"""

import errno
import os
import stat
from pathlib import Path
from shutil import copy2, copytree
from subprocess import run, PIPE
from warnings import warn

from .fs import FsPath
from .afs import AfsPath
from .eos import EosPath
from . import afs, eos_methods, fs_methods


def _mounted(path):
    if isinstance(path, EosPath):
        return eos_methods._mounted(path)
    if isinstance(path, AfsPath):
        return afs._mounted(path)
    return True


def _native_type(path, *, follow_symlinks=True):
    try:
        return os.stat(path, follow_symlinks=follow_symlinks).st_mode
    except (FileNotFoundError, NotADirectoryError):
        return None


def _use_xrdfs(path, method):
    """Use XRootD metadata only where native or EOS CLI metadata is unavailable."""
    from . import _skip_afs_software, _skip_eos_software, _force_eoscmd
    if method in ('mount', 'eoscmd') or _mounted(path) or _force_eoscmd:
        return False
    if isinstance(path, EosPath):
        if _skip_eos_software or eos_methods._eoscmd_installed:
            return False
    elif isinstance(path, AfsPath):
        if _skip_afs_software:
            return False
    else:
        return False
    return fs_methods._xrdfs_installed and fs_methods._xrootd_url(path) is not None


def _exists(path, method, *, follow_symlinks=True):
    if method == 'mount' or _mounted(path):
        return _native_type(path, follow_symlinks=follow_symlinks) is not None
    if _use_xrdfs(path, method):
        if not follow_symlinks:
            raise NotImplementedError("XRootD metadata cannot test a symlink itself.")
        return fs_methods._xrdfs_stat(path) is not None
    return path.exists(follow_symlinks=follow_symlinks)


def _is_dir(path, method, *, follow_symlinks=True):
    if method == 'mount' or _mounted(path):
        mode = _native_type(path, follow_symlinks=follow_symlinks)
        return mode is not None and stat.S_ISDIR(mode)
    if _use_xrdfs(path, method):
        if not follow_symlinks:
            raise NotImplementedError("XRootD metadata cannot test a symlink itself.")
        info = fs_methods._xrdfs_stat(path)
        return info is not None and stat.S_ISDIR(info[0])
    return path.is_dir(follow_symlinks=follow_symlinks)


def _is_link(path, method):
    if method == 'mount' or _mounted(path):
        mode = _native_type(path, follow_symlinks=False)
        return mode is not None and stat.S_ISLNK(mode)
    if _use_xrdfs(path, method):
        raise NotImplementedError("XRootD metadata cannot distinguish symlinks.")
    return path.is_symlink()


def _identity(path):
    # Compare canonical EOS names for unmounted namespaces; for other paths
    # compare the resolved pathname. Native samefile below also detects hardlinks.
    resolved = path.resolve()
    return Path(resolved.eos_path if isinstance(resolved, EosPath) else resolved)


def _same_file(src, dst):
    if _identity(src) == _identity(dst):
        return True
    if _mounted(src) and _mounted(dst):
        try:
            return os.path.samefile(src, dst)
        except (FileNotFoundError, NotADirectoryError):
            pass
    return False


# We want to mimic the bash commands as much as possible
# cp file1 file2            file2 does not exist:         copies file1 into new file2
# cp file1 file2            file2 does exist:             copies file1 into file2 (overwrites file2)
# cp file1 file2 file3                                    error "cp: target 'file3' is not a directory"
# cp file1 link1            link points to other file:    copies file1 into link1 (overwrites the contents of the linked file without renaming it)
# cp file1 link1            link points to file1:         error "cp: 'file1' and 'link1' are the same file"
# cp file1 file2 link1                                    error "cp: target 'link1' is not a directory" (if link1 points to a file)
# cp file1 dir1                                           copies file1 into dir1 (potentially overwrites)
# cp file1 file2 ... dir1                                 copies files into dir1 (potentially overwrites)
# cp file1 file2 ... link1  link points to dir1:          copies files into dir1 (potentially overwrites)
# cp dir1 file1                                           error "cp: -r not specified; omitting directory 'dir1'"
# cp -r dir1 file1                                        error "cp: cannot overwrite non-directory 'file1' with directory 'dir1'"
# cp -r dir1 dir2           dir2 does not exist:          copies dir1 as new dir2
# cp -r dir1 dir2           dir2 does exist:              copies dir1 inside dir2
# Links are treated as the file/dir they point to, unless -P is specified,
# in which case (only for links as source argument) they are treated as separate files.


def _plan(args, recursive, follow_symlinks, method, *, moving=False):
    if len(args) < 2:
        raise ValueError("A source and destination are required.")
    if method not in (None, 'mount', 'xrdcp', 'eoscmd'):
        raise ValueError(f"Unknown copy method {method!r}.")
    sources = [FsPath(arg).expanduser().absolute() for arg in args[:-1]]
    target = FsPath(args[-1]).expanduser().absolute()
    target_is_dir = _is_dir(target, method)
    if len(sources) > 1 and not target_is_dir:
        raise NotADirectoryError(f"cp: target '{target}' is not a directory")
    entries, messages = [], []
    for src in sources:
        if moving and (_use_xrdfs(src, method) or (isinstance(src, AfsPath) and not _mounted(src))):
            raise NotImplementedError("Moving an unmounted XRootD source requires symlink-safe metadata and deletion.")
        if not _exists(src, method, follow_symlinks=follow_symlinks):
            raise FileNotFoundError(f"Source {src} does not exist.")
        is_dir = _is_dir(src, method, follow_symlinks=follow_symlinks)
        if is_dir and not recursive:
            messages.append(f"cp: -r not specified; omitting directory '{src}'")
            continue
        dst = target / src.name if target_is_dir else target
        # Remote copy clients can replace a destination link rather than its
        # contents. Resolve it explicitly when the native namespace is available.
        if not _use_xrdfs(dst, method) and _is_link(dst, method):
            if not _mounted(dst):
                raise NotImplementedError(f"Cannot resolve unmounted destination symlink {dst}.")
            dst = dst.resolve()
        if not _is_dir(dst.parent, method):
            raise FileNotFoundError(f"Destination directory {dst.parent} does not exist.")
        if _same_file(src, dst):
            raise OSError(f"cp: '{src}' and '{dst}' are the same file")
        if is_dir and _identity(src) in _identity(dst).parents:
            raise OSError(f"cp: cannot copy a directory, '{src}', into itself, '{dst}'")
        if is_dir and _exists(dst, method) and not _is_dir(dst, method):
            raise NotADirectoryError(f"cp: cannot overwrite non-directory '{dst}' with directory '{src}'")
        if not is_dir and _is_dir(dst, method):
            raise IsADirectoryError(f"cp: cannot overwrite directory '{dst}' with file '{src}'")
        entries.append((src, dst, is_dir))
    if moving:
        # Avoid deleting a source that is also a destination, or a child of
        # another source, after a multi-source copy. This is not a swap API.
        srcs = [_identity(src) for src, _, _ in entries]
        dsts = [_identity(dst) for _, dst, _ in entries]
        if len(set(dsts)) != len(dsts) or len(set(srcs)) != len(srcs):
            raise ValueError("Overlapping sources or destinations in move.")
        for source, _, _ in entries:
            if any(_same_file(source, destination) for _, destination, _ in entries):
                raise ValueError("A move destination aliases a source.")
        for ii, src in enumerate(srcs):
            if any(src == dst or src in dst.parents or dst in src.parents
                   for dst in dsts):
                raise ValueError("A move destination overlaps a source.")
            if any(src in other.parents or other in src.parents
                   for jj, other in enumerate(srcs) if ii != jj):
                raise ValueError("Overlapping sources in move.")
    return entries, messages


def _methods(src, dst, method):
    from . import (_skip_afs_software, _skip_eos_software, _force_xrdcp,
                   _force_eoscmd)
    eos = isinstance(src, EosPath) or isinstance(dst, EosPath)
    on_afs = isinstance(src, AfsPath) or isinstance(dst, AfsPath)
    if not eos and not on_afs:
        if method not in (None, 'mount'):
            raise ValueError(f"Cannot use {method} for local paths.")
        return ['mount']
    if _force_xrdcp and _force_eoscmd:
        raise ValueError("Cannot force both xrdcp and eos.")
    forced = 'xrdcp' if _force_xrdcp else 'eoscmd' if _force_eoscmd else None
    if method is not None and forced is not None and method != forced:
        raise ValueError(f"Copy method {method} conflicts with forced {forced}.")
    selected = method or forced
    methods = []
    if (selected in (None, 'xrdcp') and not (eos and _skip_eos_software)
            and not (on_afs and _skip_afs_software) and fs_methods._xrdcp_installed):
        methods.append('xrdcp')
    if selected in (None, 'eoscmd') and eos and not _skip_eos_software and eos_methods._eoscmd_installed:
        methods.append('eoscmd')
    if selected == 'mount' or (selected is None and _mounted(src) and _mounted(dst)):
        methods.append('mount')
    if not methods:
        raise OSError(f"No accessible copy backend for {src} -> {dst} (method={selected}).")
    return methods


def _copy_mount(src, dst, recursive, follow_symlinks):
    # Use the actual mounted spelling (os.fspath), not the canonical EOS URL
    # or as_posix() name, which may refer to a different mount alias.
    if recursive:
        copytree(os.fspath(src), os.fspath(dst), symlinks=not follow_symlinks,
                 copy_function=copy2, dirs_exist_ok=True)
    else:
        copy2(os.fspath(src), os.fspath(dst), follow_symlinks=follow_symlinks)


def _run_copy(src, dst, method, *, recursive=False):
    env = os.environ.copy()
    if method == 'xrdcp':
        env = fs_methods._xrootd_env()
        command = ['xrdcp', '--cksum', 'adler32', '--force', '--nopbar', '--rm-bad-cksum']
        if recursive:
            command.append('-r')
        paths = [fs_methods._xrootd_url(p) or os.fspath(p) for p in (src, dst)]
    else:
        if isinstance(src, EosPath) and isinstance(dst, EosPath) and src.mgm != dst.mgm:
            raise NotImplementedError("Cross-instance EOS copies require xrdcp or a mount.")
        env['EOS_MGM_URL'] = dst.mgm if isinstance(dst, EosPath) else src.mgm
        command = ['eos', 'cp']
        if recursive:
            command.append('-r')
        paths = [p.eos_path if isinstance(p, EosPath) else os.fspath(p) for p in (src, dst)]
    if recursive:
        # Both arguments denote directories, not a file or an implicit child.
        paths = [p.rstrip('/') + '/' for p in paths]
    command += paths
    result = run(command, stdout=PIPE, stderr=PIPE, env=env)
    if result.returncode:
        raise OSError(f"Failed {' '.join(command)} (exit {result.returncode}):\n"
                      f"{result.stderr.decode('utf-8', errors='replace').strip()}")
    if not _exists(dst, method):
        raise OSError(f"Copy reported success but destination {dst} is absent.")
    return result.stdout.decode('utf-8', errors='replace').strip()


def _mkdir_copy(path, method):
    """Create a destination directory using an available namespace backend."""
    if _mounted(path):
        Path(path).mkdir(parents=True, exist_ok=True)
    elif _use_xrdfs(path, method):
        from urllib.parse import urlsplit
        url = urlsplit(fs_methods._xrootd_url(path))
        command = ['xrdfs', f'{url.scheme}://{url.netloc}', 'mkdir', '-p',
                   '/' + url.path.lstrip('/')]
        result = run(command, stdout=PIPE, stderr=PIPE, env=fs_methods._xrootd_env())
        if result.returncode:
            raise OSError(f"Failed {' '.join(command)}: "
                          f"{result.stderr.decode('utf-8', errors='replace').strip()}")
    else:
        path.mkdir(parents=True, exist_ok=True)


def _recursive_manifest(src, dst):
    """Scan a mounted tree without subprocesses; None means use manual copy.

    Bulk clients differ in their treatment of symlinks. Use the existing
    per-file path for such trees, including destination symlinks.
    """
    manifest = []
    source, target = Path(src), Path(dst)
    if source.is_symlink():
        return None
    check_target = _mounted(dst) and target.exists()
    stack = [(source, Path())]
    while stack:
        directory, relative = stack.pop()
        if check_target and (target / relative).is_symlink():
            return None
        empty = True
        with os.scandir(directory) as entries:
            for entry in entries:
                empty = False
                child_rel = relative / entry.name
                if entry.is_symlink():
                    return None
                if check_target and (target / child_rel).is_symlink():
                    return None
                if entry.is_dir(follow_symlinks=False):
                    stack.append((Path(entry.path), child_rel))
                else:
                    info = entry.stat(follow_symlinks=False)
                    if not stat.S_ISREG(info.st_mode):
                        raise OSError(f"Cannot copy non-regular file {entry.path}")
                    manifest.append((child_rel, info.st_size))
        if empty:
            manifest.append((relative, None))
    return manifest


def _copy_recursive_fast(src, dst, method, *, moving):
    """Restore the original recursive fast paths, with a safe fallback.

    Return None if the fast path is not applicable (as opposed to a failed
    command, which raises). A mounted source permits verifying the layout
    and preserving empty directories without a remote command per file.
    """
    if method == 'xrdcp':
        # As in the original implementation, use -r only for a local target.
        if isinstance(dst, (EosPath, AfsPath)):
            return None
    elif eos_methods._eos_version_int < 9000000:
        # EOS 5.2.21 did not reliably support recursive cp.
        return None
    if method == 'eoscmd' and isinstance(src, EosPath) and isinstance(dst, EosPath) and src.mgm != dst.mgm:
        return None
    if not _mounted(src) or not Path(src).is_dir():
        if moving or method != 'xrdcp' or not isinstance(src, (EosPath, AfsPath)):
            return None
        # A remote-only source cannot be enumerated with pathlib. Preserve
        # the previous recursive download support, but never delete it.
        _mkdir_copy(dst, method)
        return _run_copy(src, dst, method, recursive=True)
    if moving and (not _mounted(dst) or Path(dst).exists()):
        # Do not delete a tree based on an unverified bulk upload, or on
        # old destination files that could mask a wrong recursive layout.
        return None
    manifest = _recursive_manifest(src, dst)
    if manifest is None:
        return None
    _mkdir_copy(dst, method)
    # The bulk client may not transfer empty directories at all.
    if any(size is not None for _, size in manifest):
        output = _run_copy(src, dst, method, recursive=True)
    else:
        output = ''
    for relative, size in manifest:
        destination = dst / relative
        if size is None:
            _mkdir_copy(destination, method)
        elif _mounted(dst):
            try:
                info = Path(destination).stat()
            except FileNotFoundError as err:
                raise OSError(f"Recursive copy omitted {destination}") from err
            if not stat.S_ISREG(info.st_mode) or info.st_size != size:
                raise OSError(f"Recursive copy produced an incorrect file: {destination}")
    return output


def _copy_remote(src, dst, recursive, follow_symlinks, method, *, moving=False):
    if not follow_symlinks:
        # Neither CLI guarantees preservation of symlinks. The mount backend
        # does, so fail here and let an automatic copy try it instead.
        if recursive or src.is_symlink():
            raise NotImplementedError("Remote symlink-preserving copies require a mount.")
    if not recursive:
        return _run_copy(src, dst, method)
    output = _copy_recursive_fast(src, dst, method, moving=moving)
    if output is not None:
        return output
    if not _mounted(src) or not Path(src).is_dir():
        raise NotImplementedError("Recursive remote transfer requires an accessible source mount.")
    output = []
    def walk(directory, target, ancestors):
        info = os.stat(directory)
        key = (info.st_dev, info.st_ino)
        if key in ancestors:
            raise OSError(errno.ELOOP, f"Symlink cycle in {directory}")
        ancestors = ancestors | {key}
        _mkdir_copy(target, method)
        for child in Path(directory).iterdir():
            child = FsPath(child)
            destination = target / child.name
            if _mounted(destination) and _is_link(destination, method):
                destination = destination.resolve()
                if (_same_file(child, destination) or _identity(src) == _identity(destination)
                        or _identity(src) in _identity(destination).parents):
                    raise OSError(f"Copy destination link aliases its source tree: {destination}")
            if Path(child).is_dir():
                walk(child, destination, ancestors)
            elif Path(child).is_file():
                output.append(_run_copy(child, destination, method))
            else:
                raise OSError(f"Cannot copy non-regular file {child}")
    walk(src, dst, set())
    return '\n'.join(output)


def _copy_entries(entries, messages, follow_symlinks, method, *, moving=False):
    for src, dst, recursive in entries:
        errors = []
        for backend in _methods(src, dst, method):
            try:
                if backend == 'mount':
                    _copy_mount(src, dst, recursive, follow_symlinks)
                    output = os.fspath(dst)
                else:
                    output = _copy_remote(src, dst, recursive, follow_symlinks,
                                          backend, moving=moving)
            except (OSError, NotImplementedError) as err:
                errors.append(f"{backend}: {err}")
            else:
                if errors:
                    warn('Copy succeeded using fallback: ' + '; '.join(errors), RuntimeWarning)
                if output:
                    messages.append(output)
                break
        else:
            raise OSError(f"Failed copy {src} -> {dst}: " + '; '.join(errors))
    return '\n'.join(messages)


def cp(*args, recursive=False, follow_symlinks=True, method=None):
    """Copy one or more sources using shell-style destination semantics.

    ``method`` may be 'mount', 'xrdcp', or 'eoscmd'; None tries available
    backends. Directories require recursive=True (copy_to sets this by
    default). Symlink preservation requires a mounted transfer. Returns
    informational text; failures raise OSError rather than returning success.
    """
    entries, messages = _plan(args, recursive, follow_symlinks, method)
    return _copy_entries(entries, messages, follow_symlinks, method)


def mv(*args, follow_symlinks=True, method=None):
    """Copy all sources successfully before removing any of them.

    This is not an atomic multi-file operation. A source symlink is unlinked,
    never recursively deleted, even when its contents were copied.
    """
    entries, messages = _plan(args, True, follow_symlinks, method, moving=True)
    result = _copy_entries(entries, messages, follow_symlinks, method, moving=True)
    for src, _, recursive in entries:
        if method == 'mount':
            if _is_link(src, method) or not recursive:
                Path(src).unlink()
            else:
                from shutil import rmtree
                rmtree(Path(src))
        elif _is_link(src, method) or not recursive:
            src.unlink()
        else:
            src.rmtree()
    return result
