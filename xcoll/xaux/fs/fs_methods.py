# copyright ############################### #
# This file is part of the Xaux Package.    #
# Copyright (c) CERN, 2024.                 #
# ######################################### #

import os
from decimal import Decimal
from shutil import which
from functools import cache
from subprocess import run, PIPE
from urllib.parse import urlsplit
import re
import stat
import errno


@cache
def _command_available(command):
    """Check PATH only when an operation needs this optional command."""
    return which(command) is not None


@cache
def _mount_available(root):
    """Check for a potential mount; credentials are checked by actual I/O."""
    try:
        return root.is_dir()
    except OSError:
        return False


def _namespace_mounted(path, root):
    """Check the native instance/cell, not just its top-level mount directory."""
    from pathlib import Path
    native = Path(path).expanduser().absolute()
    try:
        part = native.relative_to(root).parts[0]
    except ValueError:
        # A local symlink may lead into an AFS/EOS mount.
        native = native.parent.resolve() / native.name
        try:
            part = native.relative_to(root).parts[0]
        except (ValueError, IndexError):
            return False
    except IndexError:
        return False
    return _mount_available(root / part)


def __getattr__(name):
    if name == '_xrdcp_installed':
        return _command_available('xrdcp')
    if name == '_xrdfs_installed':
        return _command_available('xrdfs')
    raise AttributeError(name)


def _xrootd_url(path):
    """Return the XRootD URL of an EOS path or explicitly exported AFS path.

    AFS normally uses its mounted name. If an XRootD server exports the
    AFS namespace, XCOLL_AFS_XROOTD_URL can specify its root://host URL.
    We cannot infer that server from the AFS cell name.
    """
    from .afs import AfsPath
    from .eos import EosPath
    if isinstance(path, EosPath):
        return path.eos_path_full
    if isinstance(path, AfsPath):
        endpoint = os.environ.get('XCOLL_AFS_XROOTD_URL')
        if endpoint:
            parsed = urlsplit(endpoint)
            if (parsed.scheme not in ('root', 'roots') or not parsed.netloc
                    or parsed.path not in ('', '/') or parsed.query or parsed.fragment):
                raise ValueError("XCOLL_AFS_XROOTD_URL must be a root://host URL.")
            return endpoint.rstrip('/') + '/' + os.fspath(path.resolve())
    return None


def _xrootd_env():
    from . import _xrdcp_use_ipv4
    env = os.environ.copy()
    if _xrdcp_use_ipv4:
        env['XRD_NETWORKSTACK'] = 'IPv4'
    return env


def _xrdfs_stat(path):
    """Return (type, size) of a remote *target*, or None for a missing path.

    xrdfs stat follows symlinks and does not provide portable lstat semantics.
    Do not use this information to authorise recursive deletion.
    """
    url = _xrootd_url(path)
    if url is None:
        raise OSError(f"No XRootD endpoint configured for {path}.")
    parsed = urlsplit(url)
    command = ['xrdfs', f'{parsed.scheme}://{parsed.netloc}', 'stat',
               '/' + parsed.path.lstrip('/')]
    result = run(command, stdout=PIPE, stderr=PIPE, env=_xrootd_env())
    output = result.stdout.decode('utf-8', errors='replace')
    if result.returncode:
        error = result.stderr.decode('utf-8', errors='replace') + output
        lower = error.lower()
        if any(word in lower for word in ('permission denied', 'not authorized',
                                          'not authorised', 'authentication', '[3010]')):
            raise PermissionError(errno.EACCES, error.strip(), str(path))
        if '[3011]' in error or 'no such file or directory' in lower:
            return None
        raise OSError(f"Failed {' '.join(command)}: {error.strip()}")
    flags = re.search(r'^\s*Flags:\s*(\d+)', output, re.MULTILINE)
    size = re.search(r'^\s*Size:\s*(\d+)', output, re.MULTILINE)
    if flags is None or size is None:
        raise OSError(f"Cannot interpret xrdfs stat output for {path}: {output}")
    # XRootD protocol flags: kXR_isDir = 2, kXR_other = 4.
    flags = int(flags.group(1))
    if flags & 4:
        raise NotImplementedError(f"Unsupported XRootD file type for {path}.")
    return (stat.S_IFDIR if flags & 2 else stat.S_IFREG), int(size.group(1))


# The class os.stat_result can only be initialised with a Tuple,
# however, the contents of this Tuple can change between python versions.
# This is a rather contrived way of finding the Tuple indices that correspond
# to certain fields.
_stat_n_fields = os.stat_result.n_fields
_stat_idx = {k: [] for k in os.stat_result.__dict__ if k.startswith('st_')}
for i in range(os.stat_result.n_sequence_fields, _stat_n_fields):
    _stat_def = os.stat_result(tuple(range(i)))
    for k in _stat_def.__dir__():
        if k.startswith('st_'):
            val = getattr(_stat_def, k, None)
            if val is not None and val not in _stat_idx[k]:
                _stat_idx[k] += [val]
# Sanity check; if this fails, that certain indices are used for different fields
assert len(sum(_stat_idx.values(), [])) == len(set(sum(_stat_idx.values(), [])))

# Make a stat_result from the fields directly
def make_stat_result(stat_dict):
    """Build an os.stat_result from available named fields without inventing metadata."""
    stats = [None for _ in range(_stat_n_fields)]
    for key, val in stat_dict.items():
        if key in _stat_idx and val is not None:
            for st in _stat_idx[key]:
                stats[st] = int(val) if st < os.stat_result.n_sequence_fields else val
    return os.stat_result(tuple(stats))


def size_expand(size, binary=False):
    """Convert a size with an optional K/M/G/T suffix into bytes.

    Decimal values are accepted; binary=True uses powers of 1024.
    """
    match = re.fullmatch(r'\s*(\d+(?:\.\d+)?)\s*([kmgt]?)b?\s*',
                         str(size), flags=re.IGNORECASE)
    if match is None:
        raise ValueError(f"Invalid size {size!r}")
    amount, suffix = match.groups()
    exponent = ['', 'k', 'm', 'g', 't'].index(suffix.lower())
    return int(Decimal(amount) * (1024 if binary else 1000)**exponent)
