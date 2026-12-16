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
from .afs import AfsPath, _afs_mounted
from .eos import EosPath
from .eos_methods import _eos_mounted, _eoscmd_installed
from .fs_methods import _xrdcp_installed


def _mounted(path):
    if isinstance(path, EosPath):
        return _eos_mounted
    if isinstance(path, AfsPath):
        return _afs_mounted
    return True


def _native_type(path, *, follow_symlinks=True):
    try:
        return os.stat(path, follow_symlinks=follow_symlinks).st_mode
    except (FileNotFoundError, NotADirectoryError):
        return None


def _exists(path, method, *, follow_symlinks=True):
    if method == 'mount':
        return _native_type(path, follow_symlinks=follow_symlinks) is not None
    return path.exists(follow_symlinks=follow_symlinks)


def _is_dir(path, method, *, follow_symlinks=True):
    if method == 'mount':
        mode = _native_type(path, follow_symlinks=follow_symlinks)
        return mode is not None and stat.S_ISDIR(mode)
    return path.is_dir(follow_symlinks=follow_symlinks)


def _is_link(path, method):
    if method == 'mount':
        mode = _native_type(path, follow_symlinks=False)
        return mode is not None and stat.S_ISLNK(mode)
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


def _plan(args, recursive, follow_symlinks, method, *, moving=False):
    if len(args) < 2:
        raise ValueError("A source and destination are required.")
    if method not in (None, 'mount', 'xrdcp', 'eoscmd'):
        raise ValueError(f"Unknown copy method {method!r}.")
    sources = [FsPath(arg).expanduser().absolute() for arg in args[:-1]]
    target = FsPath(args[-1]).expanduser().absolute()
    if len(sources) > 1 and not _is_dir(target, method):
        raise NotADirectoryError(f"cp: target '{target}' is not a directory")
    entries, messages = [], []
    for src in sources:
        if not _exists(src, method, follow_symlinks=follow_symlinks):
            raise FileNotFoundError(f"Source {src} does not exist.")
        is_dir = _is_dir(src, method, follow_symlinks=follow_symlinks)
        if is_dir and not recursive:
            messages.append(f"cp: -r not specified; omitting directory '{src}'")
            continue
        dst = target / src.name if _is_dir(target, method) else target
        if not _is_dir(dst.parent, method):
            raise FileNotFoundError(f"Destination directory {dst.parent} does not exist.")
        if _same_file(src, dst):
            raise OSError(f"cp: '{src}' and '{dst}' are the same file")
        if is_dir and _identity(src) in _identity(dst).parents:
            raise OSError(f"cp: cannot copy a directory, '{src}', into itself, '{dst}'")
        if is_dir and _exists(dst, method) and not _is_dir(dst, method):
            raise NotADirectoryError(f"cp: cannot overwrite non-directory '{dst}' with directory '{src}'")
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
    afs = isinstance(src, AfsPath) or isinstance(dst, AfsPath)
    if not eos and not afs:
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
    if selected in (None, 'xrdcp') and _xrdcp_installed and not (
            (eos and _skip_eos_software) or (afs and _skip_afs_software)):
        methods.append('xrdcp')
    if selected in (None, 'eoscmd') and eos and _eoscmd_installed and not _skip_eos_software:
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
    from . import _xrdcp_use_ipv4
    env = os.environ.copy()
    if method == 'xrdcp':
        if _xrdcp_use_ipv4:
            env['XRD_NETWORKSTACK'] = 'IPv4'
        command = ['xrdcp', '--cksum', 'adler32', '--force', '--nopbar', '--rm-bad-cksum']
        if recursive:
            command.append('-r')
        command += [p.eos_path_full if isinstance(p, EosPath) else os.fspath(p)
                    for p in (src, dst)]
    else:
        if isinstance(src, EosPath) and isinstance(dst, EosPath) and src.mgm != dst.mgm:
            raise NotImplementedError("Cross-instance EOS copies require xrdcp or a mount.")
        env['EOS_MGM_URL'] = dst.mgm if isinstance(dst, EosPath) else src.mgm
        command = ['eos', 'cp'] + [p.eos_path if isinstance(p, EosPath) else os.fspath(p)
                                  for p in (src, dst)]
    result = run(command, stdout=PIPE, stderr=PIPE, env=env)
    if result.returncode:
        raise OSError(f"Failed {' '.join(command)} (exit {result.returncode}):\n"
                      f"{result.stderr.decode('utf-8', errors='replace').strip()}")
    if not dst.exists():
        raise OSError(f"Copy reported success but destination {dst} is absent.")
    return result.stdout.decode('utf-8', errors='replace').strip()


def _copy_remote(src, dst, recursive, follow_symlinks, method, *, moving=False):
    if not follow_symlinks:
        # Neither CLI guarantees preservation of symlinks. The mount backend
        # does, so fail here and let an automatic copy try it instead.
        if recursive or src.is_symlink():
            raise NotImplementedError("Remote symlink-preserving copies require a mount.")
    if not recursive:
        return _run_copy(src, dst, method)
    if not _mounted(src) or not Path(src).is_dir():
        # xrdcp supports recursive EOS-to-local copy; a move cannot safely
        # delete an unenumerated remote tree, so keep that case copy-only.
        if method == 'xrdcp' and isinstance(src, EosPath) and not isinstance(dst, (EosPath, AfsPath)) and not moving:
            return _run_copy(src, dst, method, recursive=True)
        raise NotImplementedError("Recursive remote transfer requires an accessible source mount.")
    output = []
    def walk(directory, target, ancestors):
        info = os.stat(directory)
        key = (info.st_dev, info.st_ino)
        if key in ancestors:
            raise OSError(errno.ELOOP, f"Symlink cycle in {directory}")
        ancestors = ancestors | {key}
        target.mkdir(parents=True, exist_ok=True)
        for child in Path(directory).iterdir():
            child = FsPath(child)
            destination = target / child.name
            if child.is_dir():
                walk(child, destination, ancestors)
            elif child.is_file():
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
