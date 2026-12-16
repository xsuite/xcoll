# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import os
import sys
import tempfile
from shutil import which
from subprocess import run, PIPE
from contextlib import contextmanager

from ._config import (_config_file, _legacy_config_dir, _data_dir, _lib_dir,
                      _read_config, _update_config)
from .xaux import track_construction, FsPath


@track_construction
class BaseInterface:
    _config_file = _config_file
    _legacy_config_dir = _legacy_config_dir
    _data_dir = _data_dir
    _lib_dir = _lib_dir
    _paths = {} # The value is the parent depth that needs to be brute-forced (0 = file itself, None = no brute-force)
    _optional_paths = {}
    _read_only_paths = {}
    _executables = {}

    def __init__(self, *args, **kwargs):
        self._temp_dir = None
        lib_dir = self._lib_dir.as_posix()
        if lib_dir not in sys.path:
            sys.path.append(lib_dir)
        self.load()

    def __del__(self):
        if self._temp_dir:
            self._temp_dir.cleanup()

    def __repr__(self):
        return f"<{self.__class__.__name__} at {hex(id(self))} (use .show() to see the paths)>"

    def __str__(self):
        res = ["BaseInterface"]
        res.append(f"    Configuration file:  {self._config_file.as_posix()}")
        res.append(f"    Configuration dir:   {self.config_dir.as_posix()}")
        res.append(f"    Library dir:         {self._lib_dir.as_posix()}")
        res.append(f"    Data dir:            {self._data_dir.as_posix()}")
        if self._temp_dir:
            res.append(f"    Temporary dir:       {self._temp_dir.name}")
        if self.__class__ is not BaseInterface:
            res.append("")
            res.append(f"{self.__class__.__name__}")
            for path in self._paths.keys():
                value = getattr(self, f'_{path}', None)
                path = f'{path}:'
                if value is None:
                    res.append(f"    {path:<20} None")
                else:
                    res.append(f"    {path:<20} {value.as_posix()}")
            for path in self._optional_paths.keys():
                value = getattr(self, f'_{path}', None)
                path = f'{path}:'
                if value is None:
                    res.append(f"    {path:<20} None (optional)")
                else:
                    res.append(f"    {path:<20} {value.as_posix()} (optional)")
            for path in self._read_only_paths.keys():
                value = getattr(self, path)
                path = f'{path}:'
                if value is None:
                    res.append(f"    {path:<20} None (read-only)")
                else:
                    res.append(f"    {path:<20} {value.as_posix()} (read-only)")
        return "\n".join(res)

    @property
    def config_file(self):
        """The interface configuration file."""
        return self._config_file

    @property
    def config_dir(self):
        """The directory where the configuration files are stored."""
        return self.config_file.parent

    @property
    def data_dir(self):
        """The directory where the data files are stored."""
        return self._data_dir

    @property
    def lib_dir(self):
        """The directory where the library files are stored."""
        return self._lib_dir

    @property
    def initialised(self):
        return all(getattr(self, path, None) is not None and getattr(self, path, None).exists()
                   for path in self._paths.keys())

    @property
    def compiled(self):
        raise NotImplementedError("This property should be implemented in the subclass.")

    @property
    def ready(self):
        return self.initialised and self.compiled

    @property
    def temp_dir(self):
        if not self._temp_dir:
            self._temp_dir = tempfile.TemporaryDirectory()
        return FsPath(self._temp_dir.name)

    @temp_dir.setter
    def temp_dir(self, value):
        if value is None:
            if self._temp_dir:
                self._temp_dir.cleanup()
                self._temp_dir = None
            return
        if self._temp_dir:
            self._temp_dir.cleanup()
            self._temp_dir = None
        if isinstance(value, FsPath):
            value = value.resolve()
        elif isinstance(value, str):
            value = FsPath(value).resolve()
        else:
            raise TypeError("temp_dir must be a string or FsPath.")
        if not value.exists():
            raise FileNotFoundError(f"Provided temp_dir {value} does not exist!")
        self._temp_dir = tempfile.TemporaryDirectory(dir=value)

    @temp_dir.deleter
    def temp_dir(self):
        self.temp_dir = None

    def show(self):
        """Print the interface paths."""
        print(self)

    @property
    def _config_section(self):
        return self.__class__.__name__[:-9].lower()

    def save(self):
        """Explicit assignments are saved immediately; discovered paths are not saved."""
        # Retained for compatibility with existing user scripts.

    def load(self):
        if not (self._paths or self._optional_paths):
            return
        data = _read_config(self._config_file, self._legacy_config_dir)
        data = data.get(self._config_section, {})
        for key in self._paths | self._optional_paths:
            value = os.environ.get(f'XCOLL_{key.upper()}_PATH', data.get(key))
            if value is None and key in self._executables:
                value = which(self._executables[key])
            self._set_loaded_path(key, value)

    def _set_loaded_path(self, key, value):
        # Do not call public setters (which persist explicit assignments).
        value = FsPath(value).expanduser().absolute() if value is not None else None
        setattr(self, f'_{key}', value)

    @contextmanager
    def preserve_environment(self):
        old_sys_path = sys.path.copy()
        old_os_env = os.environ.copy()
        try:
            yield self
        finally:
            sys.path[:] = old_sys_path
            os.environ.clear()
            os.environ.update(old_os_env)

    def brute_force_path(self, path):
        if path is None:
            return
        num_parents = 0
        if str(path) in self._paths:
            num_parents = self._paths[path]
            path = getattr(self, path)
        if str(path) in self._optional_paths:
            num_parents = self._optional_paths[path]
            path = getattr(self, path)
        if str(path) in self._read_only_paths:
            num_parents = self._read_only_paths[path]
            path = getattr(self, path)
        path = FsPath(path).resolve()
        if num_parents is None:
            # No brute-force required for this path
            return
        if num_parents > 0:
            path = path.parents[num_parents-1]
        if not path.exists():
            raise FileNotFoundError(f"Could not find path {path}!")
        try:
            cmd = run(['tree', path.as_posix()], stdout=PIPE, stderr=PIPE)
        except (FileNotFoundError, PermissionError):
            # No tree executable. Return as no more can be done. TODO: alternatives for mac and windows?
            return
        if cmd.returncode != 0:
            stderr = cmd.stderr.decode('UTF-8').strip()
            raise RuntimeError(f"Could not resolve {path} tree!\nError given is:\n{stderr}")

    def __getattr__(self, key):
        if key in self._paths | self._optional_paths | self._read_only_paths:
            value = getattr(self, f'_{key}', None)
            if value:
                return FsPath(value)
        else:
            raise AttributeError(f"{self.__class__.__name__} has no attribute '{key}'")

    def __setattr__(self, key, value):
        if key in self._paths.keys() or key in self._optional_paths.keys():
            value = FsPath(value).expanduser().absolute() if value is not None else None
            if not self._being_constructed():
                # Update just this setting under a lock, not the cached interface.
                _update_config(self._config_file, self._legacy_config_dir,
                               self._config_section, key, value)
            super().__setattr__(f'_{key}', value)
        elif key in self._read_only_paths.keys():
            raise AttributeError(f"Attribute '{key}' of {self.__class__.__name__} "
                               + f"is read-only!")
        else:
            super().__setattr__(key, value)

    def __delattr__(self, item):
        if item in self._paths or item in self._optional_paths:
            setattr(self, item, None)
        else:
            super().__delattr__(item)

    def assert_environment_ready(self):
        if not self.initialised:
            raise RuntimeError(f"{self.__class__.__name__} not initialised! "
                            f"Please set all paths in the interface before "
                            f"starting the engine.")
        if not self.compiled:
            raise RuntimeError(f"{self.__class__.__name__} not compiled! "
                            f"Please compile before starting the engine.")

    def assert_installed(self, program, *, program_name=None,
                         version_cmd="--version", verbose=False):
        if program_name is None:
            program_name = program
        if not hasattr(self, f'_{program}_installed'):
            try:
                cmd = run(["which", program], stdout=PIPE, stderr=PIPE)
            except Exception as err:
                new_err = RuntimeError(f"Could not run `which {program}`!")
                new_err.__cause__ = err
                setattr(self, f'_{program}_installed', [new_err, None])
            else:
                stdout = cmd.stdout.decode('UTF-8').strip()
                if cmd.returncode != 0:
                    stderr = cmd.stderr.decode('UTF-8').strip()
                    err = RuntimeError(f"Could not run `which {program}` ("
                                    f"output error code {cmd.returncode})!\n"
                                    f"Output given is:\n{stdout}\nError given "
                                    f"is:\n{stderr}")
                    setattr(self, f'_{program}_installed', [err, None])
                else:
                    file = stdout.split('\n')[0]
                    try:
                        cmd = run([program, version_cmd], stdout=PIPE, stderr=PIPE)
                    except Exception as err:
                        new_err = RuntimeError(f"Could not run `{program} {version_cmd}`!")
                        new_err.__cause__ = err
                        setattr(self, f'_{program}_installed', [file, new_err])
                    else:
                        stdout = cmd.stdout.decode('UTF-8').strip()
                        if cmd.returncode != 0:
                            stderr = cmd.stderr.decode('UTF-8').strip()
                            err = RuntimeError(f"Could not run `{program} "
                                    f"{version_cmd}` (output error code "
                                    f"{cmd.returncode})!\nOutput given is:\n"
                                    f"{stdout}\nError given is:\n{stderr}")
                            setattr(self, f'_{program}_installed', [file, err])
                        else:
                            version = stdout.split('\n')[0]
                            setattr(self, f'_{program}_installed', [file, version])
        file, version = getattr(self, f'_{program}_installed')
        if isinstance(file, Exception):
            # Which failed!
            raise file
        elif isinstance(version, Exception):
            # Version command failed!
            if verbose:
                print(f"Found {program_name} in {file}", flush=True)
            raise version
        else:
            if verbose:
                print(f"Found {program_name} ({version}) in {file}", flush=True)
            return file, version


    def assert_gcc_installed(self, minimum_version=9, verbose=False):
        gcc = os.environ.get('CC', 'gcc')
        _, version = self.assert_installed(gcc, program_name='CC', version_cmd='-dumpversion',
                                           verbose=verbose)
        if int(version.split('.')[0]) < minimum_version:
            raise RuntimeError(f"Need gcc {minimum_version} or higher, but found gcc {version}!")

    def assert_gxx_installed(self, minimum_version=9, verbose=False):
        gxx = os.environ.get('CXX', 'g++')
        _, version = self.assert_installed(gxx, program_name='CXX', version_cmd='-dumpversion',
                                           verbose=verbose)
        if int(version.split('.')[0]) < minimum_version:
            raise RuntimeError(f"Need gxx {minimum_version} or higher, but found gxx {version}!")

    def assert_gfortran_installed(self, minimum_version=9, verbose=False):
        gfortran = os.environ.get('FC', 'gfortran')
        _, version = self.assert_installed(gfortran, program_name='FC', version_cmd='-dumpversion',
                                           verbose=verbose)
        if int(version.split('.')[0]) < minimum_version:
            raise RuntimeError(f"Need gfortran {minimum_version} or higher, but found gfortran {version}!")

    def whoami(self):
        if not hasattr(self, '_whoami'):
            # Get username
            cmd = run(["whoami"], stdout=PIPE, stderr=PIPE)
            if cmd.returncode == 0:
                self._whoami = cmd.stdout.decode('UTF-8').strip().split('\n')[0]
            else:
                stderr = cmd.stderr.decode('UTF-8').strip().split('\n')
                raise RuntimeError(f"Could not find username! Error given is:\n{stderr}")
        return self._whoami

    def running_processes(self):
        # Get fluka processes for this user
        cmd = run(["ps", "-u", self.whoami()], stdout=PIPE, stderr=PIPE)
        if cmd.returncode == 0:
            return cmd.stdout.decode('UTF-8').strip().split('\n')
        else:
            stderr = cmd.stderr.decode('UTF-8').strip().split('\n')
            raise RuntimeError(f"Could not list running processes! Error given is:\n{stderr}")
