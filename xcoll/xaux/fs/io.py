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


def _eos_server_enabled(path, method):
    """A remote EOS operation must not trust a potentially stale FUSE mount."""
    from . import _skip_eos_software
    return (isinstance(path, EosPath) and method != 'mount'
            and not _skip_eos_software
            and (eos_methods._eoscmd_installed or fs_methods._xrdfs_installed))


def _eos_server_stat(path, method, *, follow_symlinks=True):
    """Return (file type, size) from the server, never from FUSE.

    The EOS CLI identifies symlinks; xrdfs stat describes their targets.
    """
    from . import _force_eoscmd
    if eos_methods._eoscmd_installed:
        try:
            mode, size = eos_methods._get_type(path, _force=True)
        except FileNotFoundError:
            return None
        if mode is None:
            raise OSError(f"Server metadata unavailable for {path}.")
        if mode != stat.S_IFLNK or not follow_symlinks:
            return mode, size
        # A mounted link may point outside EOS, so prefer native resolution
        # when the link is visible. For an unmounted link, only XRootD can
        # potentially report the target (not its link metadata).
        if Path(path).is_symlink():
            resolved = path.resolve()
            if Path(resolved) == Path(path):
                raise OSError(errno.ELOOP, f"Symlink cycle in {path}")
            return _copy_stat(resolved, method)
        if not _force_eoscmd and fs_methods._xrdfs_installed:
            return fs_methods._xrdfs_stat(path)
        raise OSError(f"Cannot resolve EOS symlink {path} through the mount.")
    if (method != 'eoscmd' and not _force_eoscmd
            and fs_methods._xrdfs_installed and follow_symlinks):
        return fs_methods._xrdfs_stat(path)
    raise NotImplementedError(f"Server metadata with the required semantics is unavailable for {path}.")


def _copy_stat(path, method):
    """Follow links and get the type and size used to verify a transfer."""
    if isinstance(path, EosPath) and method != 'mount':
        return _eos_server_stat(path, method)
    if (method == 'xrdcp' and isinstance(path, AfsPath)
            and fs_methods._xrootd_url(path) is not None):
        if not fs_methods._xrdfs_installed:
            raise NotImplementedError("xrdfs is required to verify an exported AFS path.")
        return fs_methods._xrdfs_stat(path)
    try:
        info = os.stat(path)
    except (FileNotFoundError, NotADirectoryError):
        return None
    return stat.S_IFMT(info.st_mode), info.st_size


def _exists(path, method, *, follow_symlinks=True):
    if (_eos_server_enabled(path, method)
            and (follow_symlinks or eos_methods._eoscmd_installed)):
        return _eos_server_stat(path, method, follow_symlinks=follow_symlinks) is not None
    if method == 'mount' or _mounted(path):
        return _native_type(path, follow_symlinks=follow_symlinks) is not None
    if _use_xrdfs(path, method):
        if not follow_symlinks:
            raise NotImplementedError("XRootD metadata cannot test a symlink itself.")
        return fs_methods._xrdfs_stat(path) is not None
    return path.exists(follow_symlinks=follow_symlinks)


def _is_dir(path, method, *, follow_symlinks=True):
    if (_eos_server_enabled(path, method)
            and (follow_symlinks or eos_methods._eoscmd_installed)):
        info = _eos_server_stat(path, method, follow_symlinks=follow_symlinks)
        return info is not None and stat.S_ISDIR(info[0])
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
    if _eos_server_enabled(path, method) and eos_methods._eoscmd_installed:
        info = _eos_server_stat(path, method, follow_symlinks=False)
        return info is not None and stat.S_ISLNK(info[0])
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
        if moving and (_use_xrdfs(src, method)
                       or (isinstance(src, AfsPath) and not _mounted(src))
                       or (_eos_server_enabled(src, method)
                           and not eos_methods._eoscmd_installed)):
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
            if not _mounted(dst) or not Path(dst).is_symlink():
                raise NotImplementedError(f"Cannot resolve destination symlink {dst} through the mount.")
            dst = dst.resolve()
        if not _is_dir(dst.parent, method):
            raise FileNotFoundError(f"Destination directory {dst.parent} does not exist.")
        if (not _eos_server_enabled(dst, method) or _exists(dst, method, follow_symlinks=follow_symlinks)) \
        and _same_file(src, dst):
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


def _mount_matches(path, expected):
    try:
        native = os.stat(path)
    except OSError:
        return False
    return (stat.S_IFMT(native.st_mode) == expected[0]
            and (expected[0] != stat.S_IFREG or native.st_size == expected[1]))


def _refresh_eos_mount(path, expected):
    """Try a read-only refresh of the relevant FUSE directory.

    EOS FUSE implementations can refresh directory metadata on eos.ttime
    queries (EosFuse::getxattr). A directory listing can also refresh
    entries. Neither guarantees invalidation of the kernel negative cache.
    Do not change timestamps, permissions or shared mount configuration.
    """
    parent = Path(path).parent
    getxattr = getattr(os, 'getxattr', None)
    if getxattr is not None:
        try:
            getxattr(parent, 'eos.ttime')
        except OSError:
            pass  # Unsupported or inaccessible xattr on this mount.
        if _mount_matches(path, expected):
            return True
    try:
        with os.scandir(parent) as entries:
            for entry in entries:
                if entry.name == path.name:
                    break
    except OSError:
        pass
    return _mount_matches(path, expected)


def _verify_copy(dst, method, expected):
    """Verify the destination; distinguish FUSE visibility from success."""
    observed = _copy_stat(dst, method)
    if observed is None:
        raise OSError(f"Copy reported success but destination {dst} is absent.")
    if observed[0] != expected[0] or (expected[0] == stat.S_IFREG
                                      and observed[1] != expected[1]):
        raise OSError(f"Copy produced an incorrect destination {dst}: "
                      f"expected {expected}, observed {observed}.")
    if (isinstance(dst, EosPath) and _mounted(dst)
            and not _mount_matches(dst, observed)
            and not _refresh_eos_mount(dst, observed)):
        # Do not drop shared caches, sleep, or repeat a verified transfer.
        warn("EOS transfer verified on the server, but the mounted view "
             "is stale or inaccessible. Use method='mount' when immediate "
             "POSIX visibility is required.", RuntimeWarning, stacklevel=2)


def _run_copy(src, dst, method, *, recursive=False, expected=None):
    if expected is None:
        expected = (stat.S_IFDIR, None) if recursive else _copy_stat(src, method)
    if expected is None:
        raise FileNotFoundError(f"Source {src} does not exist.")
    if not recursive and expected[0] != stat.S_IFREG:
        raise OSError(f"Cannot copy non-regular file {src}.")
    if isinstance(dst, EosPath) and not _eos_server_enabled(dst, method):
        raise NotImplementedError("An EOS metadata client is required to verify remote copies.")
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
    _verify_copy(dst, method, expected)
    return result.stdout.decode('utf-8', errors='replace').strip()


def _mkdir_copy(path, method):
    """Create a destination directory using an available namespace backend."""
    if _eos_server_enabled(path, method) and eos_methods._eoscmd_installed:
        eos_methods._run_eos(['eos', 'mkdir', '-p', path.eos_path],
                             mgm=path.mgm, _force=True)
    elif _use_xrdfs(path, method) or _eos_server_enabled(path, method):
        from urllib.parse import urlsplit
        url = urlsplit(fs_methods._xrootd_url(path))
        command = ['xrdfs', f'{url.scheme}://{url.netloc}', 'mkdir', '-p',
                   '/' + url.path.lstrip('/')]
        result = run(command, stdout=PIPE, stderr=PIPE, env=fs_methods._xrootd_env())
        if result.returncode:
            raise OSError(f"Failed {' '.join(command)}: "
                          f"{result.stderr.decode('utf-8', errors='replace').strip()}")
    elif _mounted(path):
        Path(path).mkdir(parents=True, exist_ok=True)
    else:
        path.mkdir(parents=True, exist_ok=True)


def _source_children(directory, method):
    """List the actual source namespace, rather than cached FUSE entries.

    The remote clients return a line-oriented listing. Reject unexpected
    entries; do not silently interpret a malformed listing as an empty tree.
    """
    if not _eos_server_enabled(directory, method):
        return [FsPath(child) for child in Path(directory).iterdir()]
    from . import _force_eoscmd
    if method != 'eoscmd' and not _force_eoscmd and fs_methods._xrdfs_installed:
        command = ['xrdfs', directory.mgm, 'ls', directory.eos_path]
        result = fs_methods.run(command, stdout=PIPE, stderr=PIPE,
                                env=fs_methods._xrootd_env())
        if result.returncode:
            raise OSError(f"Failed {' '.join(command)}: "
                          f"{result.stderr.decode('utf-8', errors='replace').strip()}")
        output = result.stdout.decode('utf-8')
    else:
        _, output = eos_methods._run_eos(['eos', 'ls', '-a', directory.eos_path],
                                         mgm=directory.mgm, _force=True)
    names = []
    for line in output.splitlines():
        if line in ('.', '..'):
            continue
        line = line.rstrip('/')
        if line.startswith('/'):
            if Path(line).parent.as_posix() != directory.eos_path:
                raise OSError(f"Unexpected server directory entry {line!r} for {directory}.")
            line = Path(line).name
        if not line or '/' in line or line in ('.', '..') or line in names:
            raise OSError(f"Unexpected server directory entry {line!r} for {directory}.")
        names.append(line)
    return [directory / name for name in names]


def _recursive_manifest(src, dst, method):
    """Scan a mounted tree; None means use server-aware manual copy.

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
            entries = list(entries)
            remote_dir = FsPath(directory)
            if _eos_server_enabled(remote_dir, method):
                # A stale listing must not authorise deletion of an
                # incomplete tree. Fall back to the server-aware walk.
                if {entry.name for entry in entries} != {
                        child.name for child in _source_children(remote_dir, method)}:
                    return None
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
    if _eos_server_enabled(dst, method) and _exists(dst, method):
        # A remote destination may contain links missing from the mount.
        # The per-file path checks the actual destination namespace.
        return None
    if moving and (not _mounted(dst) or _exists(dst, method)):
        # Do not delete a tree based on an unverified bulk upload, or on
        # old destination files that could mask a wrong recursive layout.
        return None
    manifest = _recursive_manifest(src, dst, method)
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
            _verify_copy(destination, method, (stat.S_IFDIR, None))
        else:
            _verify_copy(destination, method, (stat.S_IFREG, size))
    return output


def _copy_remote(src, dst, recursive, follow_symlinks, method, *, moving=False):
    if not follow_symlinks:
        # Neither CLI guarantees preservation of symlinks. The mount backend
        # does, so fail here and let an automatic copy try it instead.
        if recursive or _is_link(src, method):
            raise NotImplementedError("Remote symlink-preserving copies require a mount.")
    if not recursive:
        return _run_copy(src, dst, method)
    output = _copy_recursive_fast(src, dst, method, moving=moving)
    if output is not None:
        return output
    if not _eos_server_enabled(src, method) and (not _mounted(src) or not Path(src).is_dir()):
        raise NotImplementedError("Recursive remote transfer requires an accessible source namespace.")
    output = []
    def walk(directory, target, ancestors):
        if _eos_server_enabled(directory, method):
            if _is_link(directory, method):
                if not Path(directory).is_symlink():
                    raise OSError(f"Cannot resolve source symlink {directory} through the mount.")
                directory = directory.resolve()
            key = ('eos', directory.mgm, directory.eos_path) if isinstance(directory, EosPath) else None
        else:
            key = None
        if key is None:
            info = os.stat(directory)
            key = (info.st_dev, info.st_ino)
        if key in ancestors:
            raise OSError(errno.ELOOP, f"Symlink cycle in {directory}")
        ancestors = ancestors | {key}
        _mkdir_copy(target, method)
        for child in _source_children(directory, method):
            destination = target / child.name
            if not _use_xrdfs(destination, method) and _is_link(destination, method):
                if not _mounted(destination) or not Path(destination).is_symlink():
                    raise OSError(f"Cannot resolve destination symlink {destination} through the mount.")
                destination = destination.resolve()
                if (_same_file(child, destination) or _identity(src) == _identity(destination)
                        or _identity(src) in _identity(destination).parents):
                    raise OSError(f"Copy destination link aliases its source tree: {destination}")
            info = _copy_stat(child, method)
            if info is not None and stat.S_ISDIR(info[0]):
                walk(child, destination, ancestors)
            elif info is not None and stat.S_ISREG(info[0]):
                output.append(_run_copy(child, destination, method, expected=info))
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
                    if moving and _eos_server_enabled(src, method):
                        # Stale mounted contents must not become a successful
                        # fallback followed by deletion of the server source.
                        raise OSError("Cannot fall back to a potentially stale EOS "
                                      "mount for a move; use method='mount' explicitly.")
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
