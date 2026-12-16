# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2025.                 #
# ######################################### #

import json
import os
import sys
from math import floor, log10
from subprocess import run, PIPE
from contextlib import contextmanager

from ...xaux.filelock import FileLock

from ...package_env import BaseInterface
from ...xaux.fileio import _atomic_copy
from ...general import _pkg_root
from ...xaux import FsPath, track_construction, temporary_cwd


_FORTRAN_SRC   = (_pkg_root / 'scattering_routines' / 'fluka' / 'FORTRAN_src').resolve()
_FEDB_TEMPLATE = (_pkg_root / 'scattering_routines' / 'fluka' / 'fedb').resolve()


@track_construction
class FlukaInterface(BaseInterface):
    # The paths to be set. The value is the parent depth that needs to be brute-forced (0 = file itself, None = no brute-force)
    _paths = {'fluka': 2, 'flukaserver': 1, 'linebuilder': 0}
    _optional_paths = {'flair': 1}
    _read_only_paths = {'fedb': 0}
    _executables = {'fluka': 'rfluka', 'flukaserver': 'flukaserver', 'flair': 'flair'}

    def __init__(self):
        super().__init__()
        self._fedb = FsPath(os.environ.get('XCOLL_FEDB_PATH', self.data_dir / 'fedb')).expanduser().absolute()
        self._fedb_readonly = os.environ.get('XCOLL_FEDB_READONLY', '0') == '1'
        self._fedb_lock = FileLock(str(self.fedb / '.xcoll.lock'), timeout=300)
        # Initialize the FEDB
        self._init_fedb()

    @property
    def fedb(self):
        return self._fedb

    @contextmanager
    def _locked_fedb(self, write=False):
        if self._fedb_readonly:
            if write:
                raise RuntimeError(f"The FEDB at {self.fedb} is configured read-only!")
            yield
        else:
            self.fedb.mkdir(parents=True, exist_ok=True)
            # The same lock is reentrant (import_fedb calls the file setters).
            with self._fedb_lock:
                yield

    @property
    def compiled(self):
        try:
            from pyflukaf import track_fluka
            return True
        except (ModuleNotFoundError, ImportError):
            return False


    def compile(self, flukaio_lib=None, flukaio_path=None, verbose=False):
        self.lib_dir.mkdir(parents=True, exist_ok=True)
        # Check all dependencies
        self.assert_installed('make', verbose=verbose)
        self.assert_installed('cmake', verbose=verbose)
        self.assert_gcc_installed(verbose=verbose)
        self.assert_gfortran_installed(verbose=verbose)
        cwd = FsPath.cwd()

        with self.preserve_environment():
            # Get FlukaIO
            if flukaio_lib is None:
                # Check the provided FlukaIO path
                if flukaio_path is None:
                    raise ValueError("FlukaIO path must be provided!")
                flukaio_path = FsPath(flukaio_path).resolve()
                if not flukaio_path.exists():
                    raise FileNotFoundError(f"Could not find FlukaIO path {flukaio_path}!")
                self.brute_force_path(flukaio_path)
                # Copy the FlukaIO files to a temporary directory and compile it
                dest = (self.temp_dir / 'flukaio').resolve()
                dest.mkdir(parents=True, exist_ok=True)
                for path in flukaio_path.glob('*'):
                    if path.name == '.git' or path.name == 'docs' or path.name == 'tests' \
                    or path.name == 'samples':
                        continue
                    else:
                        path.copy_to(dest, method='mount')
                with temporary_cwd(dest):
                    cmd = run(['make', 'clean'], stdout=PIPE, stderr=PIPE)
                    cmd = run(['make', 'libs', 'BUILD64=Y'], stdout=PIPE, stderr=PIPE)
                    if cmd.returncode == 0:
                        if verbose:
                            print("Compiled FlukaIO successfully.")
                    else:
                        stdout = cmd.stdout.decode('UTF-8').strip()
                        stderr = cmd.stderr.decode('UTF-8').strip()
                        raise RuntimeError(f"Failed to compile FlukaIO!\n"
                                            f"Output given is:\n{stdout}\n\n"
                                            f"Error given is:\n{stderr}")
                flukaio_lib = dest  / 'lib' / 'libFlukaIO64.a'
                try:
                    flukaio_lib = [
                        fff #for ext in ['a', 'so', 'dylib', 'so.*']
                        for ll in ['lib', 'll']
                        for bb in ['64', '']
                        for fff in (dest  / 'lib').glob(f'{ll}flukaio{bb}.a',
                                                        case_sensitive=False)
                    ]
                except TypeError:
                    # Fallback; case_sensitive is not available in Python < 3.12
                    flukaio_lib = [
                        fff #for ext in ['a', 'so', 'dylib', 'so.*']
                        for ll in ['lib', 'll']
                        for bb in ['64', '']
                        for fff in (dest  / 'lib').glob(f'{ll}FlukaIO{bb}.a')
                    ]
                if len(flukaio_lib) == 0:
                    raise FileNotFoundError(f"Failed compiling FlukaIO library!\n"
                                            f"File not found in {dest / 'lib'}!")
                elif len(flukaio_lib) > 1:
                    raise RuntimeError(
                                f"Compiled into multiple FlukaIO libraries!"
                                + f"\nFiles found in {dest / 'lib'}:\n"
                                + "\n".join([f.as_posix() for f in flukaio_lib]))
                flukaio_lib = flukaio_lib[0]
            flukaio_lib = FsPath(flukaio_lib).resolve()
            if not flukaio_lib.is_file():
                raise FileNotFoundError(f"Could not find FlukaIO library {flukaio_lib}!")

            # Copy the FORTRAN source files to the temporary directory and compile it
            dest = (self.temp_dir / 'FORTRAN_src').resolve()
            dest.mkdir(parents=True, exist_ok=True)
            flukaio_lib.copy_to(dest / 'libFlukaIO.a', method='mount') # Hard-coded name because FORTRAN_src expects it
            for path in _FORTRAN_SRC.glob('*'):
                path.copy_to(dest, method='mount')
            with temporary_cwd(dest):
                cmd = run([sys.executable, '-m', 'numpy.f2py', '-m', 'pyflukaf', 'pyfluka.f90',
                        '--quiet'], stdout=PIPE, stderr=PIPE)
                if cmd.returncode == 0:
                    if verbose:
                        print("Created numpy FORTRAN headers.")
                else:
                    stderr = cmd.stderr.decode('UTF-8').strip()
                    raise RuntimeError(f"Failed to create numpy FORTRAN headers!\nError given is:\n{stderr}")
                cmd = run(['meson', 'setup', 'build'], stdout=PIPE, stderr=PIPE)
                if cmd.returncode == 0:
                    if verbose:
                        print("Setup meson build successfully.")
                else:
                    stdout = cmd.stdout.decode('UTF-8').strip()
                    stderr = cmd.stderr.decode('UTF-8').strip()
                    raise RuntimeError(f"Failed to setup meson build!\n"
                                    f"Output given is:\n{stdout}\n\n"
                                    f"Error given is:\n{stderr}")
                cmd = run(["meson", "compile", "-C", "build"], stdout=PIPE, stderr=PIPE)
                if cmd.returncode == 0:
                    if verbose:
                        print(cmd.stdout.decode('UTF-8').strip())
                        print("Compiled pyflukaf successfully.")
                else:
                    stdout = cmd.stdout.decode('UTF-8').strip()
                    stderr = cmd.stderr.decode('UTF-8').strip()
                    raise RuntimeError(f"Failed to compile pyflukaf!\n"
                                    f"Output given is:\n{stdout}\n\n"
                                    f"Error given is:\n{stderr}")
            # Collect the compiled shared library
            so = list((dest / 'build').glob('pyflukaf.*so'))
            if len(so) > 1:
                raise RuntimeError(f"Compiled into multiple pyflukaf shared libraries!")
            if len(so) == 0:
                raise RuntimeError(f"Failed pyFLUKA compilation! No shared library"
                                f" found in {dest / 'build'}!")
            so = so[0]
            # Publish only complete files, and only after the build succeeds.
            _atomic_copy(so, self.lib_dir / so.name)
            _atomic_copy(flukaio_lib, self.lib_dir / 'libflukaio.a')
            sys.path_importer_cache.pop(self.lib_dir.as_posix(), None)
            if verbose:
                print(f"Created pyFLUKA shared library in {self.lib_dir / so.name}.")
                print(f"Installed FlukaIO archive in {self.lib_dir / 'libflukaio.a'}.")
            # Clean up the temporary directory
            self.temp_dir = None


    def import_fedb(self, fedb_path, verbose=False, overwrite=False):
        with self._locked_fedb(write=True):
            self._import_fedb(fedb_path, verbose=verbose, overwrite=overwrite)

    def _import_fedb(self, fedb_path, verbose=False, overwrite=False):
        import xcoll as xc
        fedb_path = FsPath(fedb_path)
        if not fedb_path.exists():
            raise FileNotFoundError(f"Could not find FEDB {fedb_path}!")
        self._init_fedb(overwrite=True)  # Always overwrite the build-in FEDB (for in-between modifications in Xcoll)
        # Get assemblies
        for file in fedb_path.glob(f'assemblies/*.lbp'):
            meta = _FEDB_TEMPLATE / 'metadata' / 'coupling' / f'{file.name}.json'
            obsolete = meta.name in self._obsolete_fedb_metadata
            if obsolete and not meta.exists():
                # No authoritative replacement: do not discard custom metadata.
                continue
            if (self.fedb / 'assemblies' / file.name).exists() and not (overwrite or obsolete):
                if verbose:
                    print(f"Warning: Assembly {file.name} already exists in Xcoll. "
                         + "Use overwrite=True to overwrite it.")
                continue
            if meta.exists():
                pro = xc.FlukaAssembly.from_json(meta)
                if verbose:
                    print(f"Imported assembly {pro.fedb_series}_{pro.fedb_tag}")
            else:
                if verbose:
                    print(f"Warning: No metadata found for assembly {file.name} in {fedb_path}!")
                part = file.stem.split('_')
                fedb_series = part[0]
                fedb_tag = '_'.join(part[1:])
                pro = xc.FlukaAssembly(fedb_series, fedb_tag)
            pro.file = file
        # Get prototypes
        for file in fedb_path.glob(f'prototypes/*.inp'):
            meta = _FEDB_TEMPLATE / 'metadata' / 'coupling' / f'{file.name}.json'
            obsolete = meta.name in self._obsolete_fedb_metadata
            if obsolete and not meta.exists():
                continue
            if (self.fedb / 'prototypes' / file.name).exists() and not (overwrite or obsolete):
                if verbose:
                    print(f"Warning: Prototype {file.name} already exists in Xcoll. "
                         + "Use overwrite=True to overwrite it.")
                continue
            if meta.exists():
                pro = xc.FlukaPrototype.from_json(meta)
                if verbose:
                    print(f"Imported prototype {pro.fedb_series}_{pro.fedb_tag}")
            else:
                if verbose:
                    print(f"Warning: No metadata found for prototype {file.name} in {fedb_path}!")
                part = file.stem.split('_')
                fedb_series = part[0]
                fedb_tag = '_'.join(part[1:])
                pro = xc.FlukaPrototype(fedb_series, fedb_tag)
            pro.file = file
        # Get materials
        file = 'materials/materials.inp'   # TODO: need to grow file content
        _atomic_copy(fedb_path / file, self.fedb / file)
        # Get stepsizes (currently not used)
        for file in fedb_path.glob(f'stepsizes/*'):
            _atomic_copy(file, self.fedb / 'stepsizes' / file.name)
        # Link the new files into the registry
        self._init_fedb()
        self._assert_fedb_metadata_current()


    def set_fluka_environment(self):
        self.brute_force_path('fluka')
        self.brute_force_path('flukaserver')

    def set_flair_environment(self):
        self.brute_force_path('flair')

    def set_fedb_environment(self, fedb=None):
        if fedb is None:
            fedb = self.fedb
        if not fedb is False:
            self.brute_force_path(fedb)
        self.brute_force_path('linebuilder')
        if not fedb is False:
            os.environ['FEDB_PATH'] = fedb.as_posix()
        os.environ['LB_PATH'] = self.linebuilder.as_posix()
        # Brute-force the system paths
        sys.path.insert(0, (self.linebuilder / "src").as_posix())
        sys.path.insert(0, (self.linebuilder / "lib").as_posix())
        sys.path.insert(0, (self.linebuilder / "tools").as_posix())
        if not fedb is False:
            sys.path.insert(0, fedb.as_posix())


    def create_temp_fedb(self, assemblies):
        with self._locked_fedb():
            return self._create_temp_fedb(assemblies)

    def _create_temp_fedb(self, assemblies):
        self._assert_fedb_metadata_current()
        fedb = FsPath('temp_fedb').resolve()
        fedb.mkdir(parents=True)
        (fedb / 'assemblies').mkdir(parents=True)
        (fedb / 'prototypes').mkdir(parents=True)
        (fedb / 'materials').mkdir(parents=True)
        (fedb / 'stepsizes').mkdir(parents=True)
        (self.fedb / 'materials' / 'materials.inp').copy_to(fedb / 'materials' / 'materials.inp')
        for assm in assemblies:
            assm.populate_into_temp_fedb(fedb)
        return fedb


    def run_flair(self, input_file=None):
        if input_file is None:
            return
        input_file = FsPath(input_file)
        try:
            self.set_flair_environment()
        except FileNotFoundError:
            print("Flair not found. Cannot view input file.")
            return
        cmd = run([self.flair.as_posix(), input_file.as_posix()],
                  stdout=PIPE, stderr=PIPE)
        if cmd.returncode != 0:
            stderr = cmd.stderr.decode('UTF-8').strip()
            raise RuntimeError(f"Failed to run flair on input file {input_file}!\n"
                             + f"Error given is:\n{stderr}")


    # =======================
    # === Private Methods ===
    # =======================

    def _find_obsolete_fedb_metadata(self):
        obsolete = set()
        for file in (self.fedb / 'metadata').glob('*_*.json'):
            try:
                with file.open('r') as fid:
                    if 'angle' in json.load(fid):
                        obsolete.add(file.name)
            except (ValueError, UnicodeError) as err:
                raise ValueError(f"Invalid FEDB metadata in {file}!") from err
        return obsolete

    def _assert_fedb_metadata_current(self):
        if self._obsolete_fedb_metadata:
            files = ', '.join(sorted(self._obsolete_fedb_metadata))
            raise RuntimeError(
                f"The installed FEDB at {self.fedb} uses obsolete angular metadata "
                f"({files}). Please reimport the original FEDB with "
                "xc.fluka.interface.import_fedb(fedb_path). "
                "For custom metadata without a bundled replacement, back up the files "
                "and update them to use explicit angular units, then restart Python. "
                "Unresolved obsolete metadata has not been modified.")

    def _init_fedb(self, overwrite=False):
        with self._locked_fedb(write=overwrite):
            self._install_fedb(overwrite=overwrite)
            self._load_fedb_registry()

    def _install_fedb(self, overwrite=False):
        obsolete = self._find_obsolete_fedb_metadata()
        for directory in ['assemblies', 'materials', 'stepsizes', 'metadata', 'prototypes']:
            target = self.fedb / directory
            if not self._fedb_readonly:
                target.mkdir(parents=True, exist_ok=True)
            elif not target.is_dir():
                raise RuntimeError(f"Incomplete read-only FEDB: missing {target}!")
            for f in (_FEDB_TEMPLATE / directory).glob('*.*'):
                new_file = target / f.name
                # Only refresh package-owned obsolete metadata, not imported metadata.
                refresh = directory == 'metadata' and f.name in obsolete
                if overwrite or refresh or not new_file.exists():
                    if self._fedb_readonly:
                        raise RuntimeError(f"Read-only FEDB needs installation or migration: {new_file}!")
                    _atomic_copy(f, new_file)

    def _load_fedb_registry(self):
        from xcoll import FlukaPrototype
        self._obsolete_fedb_metadata = self._find_obsolete_fedb_metadata()
        if self._obsolete_fedb_metadata:
            # Keep the interface available for import_fedb(), but do not expose a
            # partially loaded registry: short names could resolve to the wrong series.
            return
        prototypes = (self.fedb / 'metadata').glob('*_*.json')
        for file in prototypes:
            FlukaPrototype.from_json(file)

    def _resolve_linebuilder_path(self, linebuilder):
        linebuilder = FsPath(linebuilder)
        # Check nesting of folders
        file_path = linebuilder / "linebuilder"
        if not file_path.exists():
            file_path = linebuilder

        for path in ["src", "lib", "tools", "src/FLUKA_builder.py",
                     "tools/expand.py"]:
            if not (file_path / path).exists():
                raise EnvironmentError(f"{path} not found at: "
                                       f"{file_path.as_posix()}")
        return file_path

    def _set_loaded_path(self, key, value):
        if key == 'linebuilder' and value is not None:
            value = FsPath(value).expanduser().absolute()
            if (value / 'linebuilder').is_dir():
                value = value / 'linebuilder'
        super()._set_loaded_path(key, value)

    def __setattr__(self, key, value):
        if key == 'linebuilder' and value is not None:
            value = self._resolve_linebuilder_path(FsPath(value).expanduser().absolute())
        super().__setattr__(key, value)


def format_fluka_float(value):
    if abs(value) > 9.99e99:
        raise ValueError(f"Value {value} is too large for FLUKA.")
    elif abs(value) < 1e-99:
        return f"{'0.0':>10}"
    if 1.e-4 <= value <= 999999999. or -1.e-4 >= value >= -99999999.:
        max_digits = 8 if value > 0 else 7
        n_decimal_digits = int(max_digits - max(floor(log10(abs(value))), 0))
        value_string = f"{value:10.{n_decimal_digits}f}"
        value_splitted = value_string.split('.')
        if len(value_splitted) == 1:
            return f"{value_string[1:]}."
        else:
            decimals = value_splitted[1]
            while decimals[-1] == '0':
                decimals = decimals[:-1]
                if decimals == '':
                    decimals = '0'
                    break
            value_string = f"{value_splitted[0]}.{decimals}"
            return f"{value_string:>10}"
    else:
        max_digits = 4 if value > 0 else 3
        value_string = f"{value:.{max_digits}E}"
        value_splitted = value_string.split('E')
        value_splitted_mant = value_splitted[0].split('.')
        if len(value_splitted_mant) == 1:
            return value_string
        else:
            decimals = value_splitted_mant[1]
            dot = '.'
            while decimals[-1] == '0':
                decimals = decimals[:-1]
                if decimals == '':
                    dot = ''
                    break
            value_string = f"{value_splitted_mant[0]}{dot}{decimals}E{value_splitted[1]}"
            return f"{value_string:>10}"
