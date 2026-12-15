# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import os
import sys
import json
import hashlib
import sysconfig
from pathlib import Path
from tempfile import TemporaryDirectory
from warnings import warn

from .general import __version__
from .xaux import FsPath
from .xaux.filelock import FileLock


def _environment_id():
    prefix = FsPath(sys.prefix).resolve()
    digest = hashlib.sha256(os.fsencode(prefix)).hexdigest()[:16]
    return f'{prefix.name}-{digest}'


def _storage_paths():
    # XCOLL_PATH sets a common storage root; the more specific
    # XCOLL_CONFIG_PATH, XCOLL_CONFIG_FILE, XCOLL_LIB_PATH and XCOLL_DATA_PATH
    # override individual locations. Set these before importing Xcoll.
    # Explicit directory overrides keep the old layout (and can be shared).
    root = os.environ.get('XCOLL_PATH')
    root = FsPath(root).expanduser().absolute() if root is not None else FsPath.home() / '.xcoll'
    env_dir = root / 'environments' / _environment_id()
    legacy = FsPath(os.environ.get('XCOLL_CONFIG_PATH', root / 'config')).expanduser().absolute()
    config_dir = legacy if 'XCOLL_CONFIG_PATH' in os.environ or 'XCOLL_PATH' in os.environ else env_dir
    config_file = FsPath(os.environ.get('XCOLL_CONFIG_FILE', config_dir / 'config.json')).expanduser().absolute()
    abi = f'{sys.implementation.cache_tag}-{sysconfig.get_platform()}'
    lib_dir = root / 'lib' if 'XCOLL_PATH' in os.environ else env_dir / 'lib' / abi
    lib_dir = FsPath(os.environ.get('XCOLL_LIB_PATH', lib_dir)).expanduser().absolute() / __version__
    data_dir = FsPath(os.environ.get('XCOLL_DATA_PATH', root / 'data')).expanduser().absolute()
    return config_file, legacy, data_dir, lib_dir


_config_file, _legacy_config_dir, _data_dir, _lib_dir = _storage_paths()


def _read_json(path):
    try:
        with path.open('r') as fid:
            data = json.load(fid)
    except (ValueError, UnicodeError) as err:
        raise ValueError(f"Invalid Xcoll configuration in {path}!") from err
    if not isinstance(data, dict):
        raise ValueError(f"Invalid Xcoll configuration in {path}!")
    return data


def _read_legacy_config(directory):
    data = {}
    for section in ['fluka', 'geant4']:
        name = f'{section}.config.json'
        current = directory / __version__ / name
        candidates = []
        files = sorted(directory.glob(f'*/{name}'))
        if current in files:
            files.remove(current)
            files.insert(0, current)
        for file in files:
            old = _read_json(file)
            # Previously discovered read-only paths are not explicit settings.
            paths = {key: value for group in ['paths', 'optional_paths']
                     for key, value in old.get(group, {}).items() if value is not None}
            if paths:
                candidates.append(paths)
                if file == current:
                    break
        if candidates:
            keys = set().union(*(dd.keys() for dd in candidates))
            data[section] = {}
            for key in sorted(keys):
                values = {dd[key] for dd in candidates if key in dd}
                if len(values) == 1:
                    data[section][key] = values.pop()
                else:
                    warn(f"Conflicting legacy Xcoll paths for {section}.{key}; "
                         "please configure this path explicitly.", stacklevel=3)
    return data


def _read_config(file, legacy_dir):
    try:
        data = _read_json(file)
    except FileNotFoundError:
        # An explicitly selected configuration never falls back to another one.
        if 'XCOLL_CONFIG_FILE' in os.environ:
            return {}
        return _read_legacy_config(legacy_dir)
    if any(not isinstance(value, dict) for value in data.values()):
        raise ValueError(f"Invalid Xcoll configuration in {file}!")
    return data


def _atomic_json_dump(data, path, **kwargs):
    with TemporaryDirectory(dir=path.parent) as tmp:
        replacement = FsPath(tmp) / path.name
        with replacement.open('w') as fid:
            json.dump(data, fid, **kwargs)
        os.replace(replacement, path)


def _atomic_copy(source, path):
    with TemporaryDirectory(dir=path.parent) as tmp:
        replacement = FsPath(tmp) / path.name
        source.copy_to(replacement, method='mount')
        os.replace(replacement, path)


def _update_config(file, legacy_dir, section, key, value):
    file = Path(file).resolve()
    file.parent.mkdir(parents=True, exist_ok=True)
    # Lock the read-modify-write operation, not just the final replacement.
    with FileLock(str(file) + '.lock', timeout=60):
        data = _read_config(file, legacy_dir)
        paths = data.setdefault(section, {})
        if value is None:
            paths.pop(key, None)
        else:
            paths[key] = value.as_posix()
        _atomic_json_dump(data, file, indent=4)
