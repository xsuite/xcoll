# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2025.                 #
# ######################################### #

import numpy as np
from pathlib import Path
from numbers import Number
from warnings import warn

import xobjects as xo
import xtrack as xt
import xtrack.particles.pdg as pdg

from .geometry import XcollGeometry
from .physics_settings import PhysicsSettingsHelper
from ..materials import Material
from ..interaction_record import InteractionRecord
from ..compare import deep_equal
from ..xaux import FsPath, ranID


class BaseEngine(xo.HybridClass):
    _xofields = {
        '_particle_ref':      xt.Particles._XoStruct,
        '_seed':              xo.UInt64,
    }

    _int32 = False
    _only_protons = False
    _element_classes = None
    _uses_input_file = False
    _uses_run_folder = False
    _multiple_input_files = False
    _physics_settings_veto_list = []

    _depends_on = [Material, InteractionRecord, xt.RandomUniform,
                   xt.RandomExponential, xt.RandomNormal, xt.RandomRutherford,
                   xt.Drift, XcollGeometry]

    def __init__(self, **kwargs):
        if self._element_classes is None:
            raise NotImplementedError(f"{self.__class__.__name__} needs to define `_element_classes`!")
        # Initialise defaults
        self._cwd = None
        self._line = None
        self._masses = None
        self._verbose = False
        self._input_file = None
        self._interface = None
        self._element_dict = {}
        self._warning_given = False
        self._element_index = 0
        self._tracking_initialised = False
        self._deactivated_elements = {}
        kwargs.setdefault('_particle_ref', xt.Particles())
        kwargs.setdefault('_seed', 0)
        super().__init__(**kwargs)
        self._physics_settings = PhysicsSettingsHelper(self)

    def __del__(self, *args, **kwargs):
        self.stop()

    def _warn(self, error=None):
        if not self._warning_given:
            print(f"Warning: Failed to import {self.__class__.__name__} interface "
                + f"(did you compile?).\n{self.name.capitalize()} elements can be installed "
                + f"but are not trackable.", flush=True)
            self._warning_given = True
        if error:
            raise error

    def _print(self, *args, **kwargs):
        if self.verbose:
            kwargs.setdefault('flush', True)
            print(*args, **kwargs)


    # ==================
    # === Properties ===
    # ==================

    @property
    def interface(self):
        if self._interface is None:
            raise RuntimeError(f"{self.__class__.__name__} interface not set up! "
                             + f"Do not manually create an instance of the engine, but use "
                             + f"xcoll.{self.__class__.__name__}.engine instead.")
        return self._interface

    @property
    def name(self):
        return self.__class__.__name__.replace('Engine', '').lower()

    @property
    def cwd(self):
        return self._cwd

    @property
    def verbose(self):
        return self._verbose

    @verbose.setter
    def verbose(self, val):
        self._verbose = val

    @property
    def line(self):
        return self._line

    @line.setter
    def line(self, val):
        if not val is None and not isinstance(val, xt.Line):
            raise ValueError("`line` has to be an xt.Line object!")
        self._line = val

    @line.deleter
    def line(self):
        self._line = None

    @property
    def particle_ref(self):
        initial = xt.Particles().to_dict()
        current = self._particle_ref.to_dict()
        if deep_equal(initial, current):
            return None
        else:
            return self._particle_ref

    @particle_ref.setter
    def particle_ref(self, val):
        if val is None:
            self._particle_ref = xt.Particles()
        else:
            if isinstance(val, xt.line.LineParticleRef):
                val = val._resolved
            if not isinstance(val, xt.Particles):
                raise ValueError("`particle_ref` has to be an xt.Particles object!")
            if val._capacity > 1:
                raise ValueError("`particle_ref` has to be a single particle!")
            pdg_id = val.pdg_id[0]
            if pdg_id == 0:
                if self._only_protons:
                    pdg_id = pdg.get_pdg_id_from_name('proton')
                else:
                    raise ValueError(f"{self.__class__.__name__} allows the use of particles "
                                   + f"different than protons. Hence, `particle_ref` "
                                   + f"needs to have a valid pdg_id.")
            elif self._only_protons and pdg_id != pdg.get_pdg_id_from_name('proton'):
                raise ValueError("{self.__class__.__name__} only supports protons!")
            self._particle_ref = val
            self._particle_ref.pdg_id[0] = pdg_id

    @particle_ref.deleter
    def particle_ref(self):
        self.particle_ref = None

    @property
    def seed(self):
        if self._seed == 0:
            return None
        else:
            return self._seed

    @seed.setter
    def seed(self, val):
        if val is None:
            val = 0
        if not isinstance(val, Number) or val < 0:
            raise ValueError("`seed` has to be a positive integer!")
        val = int(val)
        if self._int32:
            new_val = np.uint32(val)
        else:
            new_val = np.uint64(val)
        if new_val != val:
            self._print(f"Warning: type change for seed {val}. Using {new_val}.")
        self._seed = new_val

    @seed.deleter
    def seed(self):
        self.seed = None

    @property
    def input_file(self):
        if self._uses_input_file:
            return self._input_file

    @property
    def element_dict(self):
        return self._element_dict

    @property
    def capacity(self):
        warn("Attribute `capacity` is no longer used. If you are using FLUKA, "
             "and want to control the minimum length of the FORTRAN arrays, "
             "please use `minimum_free_length_fortran_array` instead.",
             FutureWarning)
    @capacity.setter
    def capacity(self, val):
        return self.capacity

    @property
    def relative_capacity(self):
        warn("Attribute `relative_capacity` is no longer used. If you are "
             "using FLUKA, and want to control the length of the FORTRAN "
             "arrays, please use `relative_length_fortran_array` instead.",
             FutureWarning)
    @relative_capacity.setter
    def relative_capacity(self, val):
        return self.relative_capacity

    def __getattr__(self, name):
        if name != '_physics_settings' and hasattr(self, '_physics_settings') \
        and name in self._physics_settings.all_flags:
            return getattr(self._physics_settings, name)
        raise AttributeError(f"'{self.__class__.__name__}' object has no "
                             f"attribute '{name}'")

    def __setattr__(self, name, value):
        if hasattr(self, '_physics_settings') \
        and name in self._physics_settings.all_flags:
            return setattr(self._physics_settings, name, value)
        return super().__setattr__(name, value)

    # ======================
    # === Public Methods ===
    # ======================

    def physics_settings(self):
        return self._physics_settings.show()

    def reset_physics_settings(self):
        return self._physics_settings.reset()

    def return_pdg_id(self, pdg_id):
        return self._physics_settings.return_pdg_id(pdg_id)

    def dont_return_pdg_id(self, pdg_id):
        return self._physics_settings.dont_return_pdg_id(pdg_id)

    def pdg_id_is_returned(self, pdg_id, q=None):
        return self._physics_settings.pdg_id_is_returned(pdg_id, q=q)


    def reset(self, *, clean=False):
        # Stop any running backend and restore temporary start() overrides.
        self.stop(clean=clean)
        # Persistent BaseEngine configuration.
        self.line = None
        self.particle_ref = None
        self.seed = None
        self.verbose = False
        self.reset_physics_settings()
        self._reset_engine_settings()


    def start(self, *, clean=True, input_file=None, **kwargs):
        if not self.interface:
            self.stop()
            raise RuntimeError(f"{self.name.capitalize()} interface not set up! "
                             + f"Do not manually create an instance of the engine.")
        self.interface.assert_environment_ready()
        if self.is_running():
            self._print("Engine already running.")
            return

        # Clean up any leftover failed runs
        self.stop(clean=clean)

        print(f"Starting {self.__class__.__name__}...   ", flush=True, end='')
        if self.verbose:
            print("", flush=True)

        try:
            kwargs = self._pre_start(**kwargs)

            # This needs to be set in the ChildEngine, either in _start_engine() or at the start of tracking
            self._tracking_initialised = False

            # Resolve input file path before defining cwd
            if input_file is not None:
                if self._multiple_input_files:
                    if isinstance(input_file, (str, Path)):
                        input_file = [input_file]
                    elif not hasattr(input_file, "__iter__"):
                        raise ValueError(
                            "`input_file` has to be a path or an iterable of paths!"
                        )
                    input_file = [
                        FsPath(f).expanduser().resolve()
                        for f in input_file
                    ]
                    for f in input_file:
                        if not f.exists():

                            raise ValueError(
                                f"Input file {f} does not exist!"
                            )
                else:
                    if not isinstance(input_file, (str, Path)):
                        raise ValueError(
                            "`input_file` has to be a string or Path!"
                        )
                    input_file = FsPath(input_file).expanduser().resolve()
                    if not input_file.exists():
                        raise ValueError(
                            f"Input file {input_file} does not exist!"
                        )

            # Set all engine properties that have a setter (this will remove these properties from the kwargs)
            self._starting_or_stopping = True # We need this to allow changing the element settings which otherwise are locked
            try:
                kwargs = self._set_engine_properties(**kwargs)

                # Do some preparations before creating the input file if needed
                kwargs = self._pre_input(**kwargs)

                # Create input file if needed (this will remove the kwargs relevant to the input file and physics)
                kwargs = self._use_input_file(input_file, **kwargs)
                if clean:
                    self.clean_input_files(clean_all=False)
            finally:
                self._starting_or_stopping = False

            # Start the engine in the ChildEngine
            self._start_engine(**kwargs)

        except BaseException as error:
            try:
                self.stop()
            except BaseException as cleanup_error:
                error.add_note(
                    "Engine cleanup after failed start also failed: "
                    f"{cleanup_error!r}"
                )
            raise

        # Done starting
        if self.verbose:
            print(f"{self.__class__.__name__} started.", flush=True)
        else:
            print(f"Done.", flush=True)


    def stop(self, clean=False, **kwargs):
        if getattr(self, '_interface', None) is None:
            return  # engine not fully set up yet: nothing to stop
        try:
            kwargs = self._stop_engine(**kwargs)
            if clean:
                self.clean(clean_all=True, **kwargs)
        finally:
            try:
                self._starting_or_stopping = True # We need this to allow changing the element settings which otherwise are locked
                self._restore_engine_properties(clean=clean)
            finally:
                self._starting_or_stopping = False
                self._warning_given = False
                self._tracking_initialised = False


    def is_running(self):
        if hasattr(self, '_starting_or_stopping') and self._starting_or_stopping:
            # We need this to allow changing the element settings which otherwise are locked
            return False
        # If we get here, we cannot say if the engine is running or not and we need an
        # implementation in the child class
        return self._is_running()


    def generate_input_file(self, *, clean=True, filename=None, **kwargs):
        '''This method manually generates an input file without starting the engine'''
        if not self._uses_input_file:
            raise ValueError(f"{self.__class__.__name__} does not use input files!")

        if self._element_dict:
            raise ValueError("Elements already assigned to engine (cannot regenerate input "
                           + "file after starting engine)!")

        # Set all engine properties that have a setter (this will remove these properties from the kwargs)
        cwd = kwargs.get('cwd')
        if cwd and FsPath(cwd).resolve() == FsPath.cwd().resolve():
            print("Warning: Cannot use current working directory as input folder. "
                + "Generating temporary folder instead.")
            kwargs.pop('cwd')
        self._starting_or_stopping = True # We need this to allow changing the element settings which otherwise are locked
        try:
            kwargs = self._set_engine_properties(**kwargs)

            # Do some preparations before creating the input file if needed
            kwargs = self._pre_input(**kwargs)

            # Create input file
            input_file, _ = self._generate_input_file(**kwargs)
            if not hasattr(input_file, '__iter__') or isinstance(input_file, (str, Path)):
                # Some engines might create multiple input files (like Fluka)
                input_file = [input_file]

            input_file = [FsPath(path) for path in input_file]

            # Move input file to desired location
            if filename is None:
                if input_file[0].parent != FsPath.cwd():
                    new_input_file = [input_file[0].rename(Path.cwd() / input_file[0].name)]
                else:
                    new_input_file = [input_file[0]]
            else:
                new_input_file = [input_file[0].rename(filename)]
            for file in input_file[1:]:
                if file.parent != new_input_file[0].parent:
                    new_input_file.append(file.rename(new_input_file[0].parent / file.name))
                else:
                    new_input_file.append(file)

            # Clean up
            if clean:
                if input_file[0].parent == new_input_file[0].parent:
                    self.clean_input_files(clean_all=False, input_file=input_file)
                else:
                    self.clean_input_files(clean_all=True, input_file=input_file)

            if self._multiple_input_files:
                return new_input_file
            return new_input_file[0]

        finally:
            try:
                self._restore_engine_properties(clean=clean)
            finally:
                self._starting_or_stopping = False


    def assert_particle_ref(self):
        if self.particle_ref is None:
            raise ValueError(f"{self.__class__.__name__} reference particle not set!")

    def assert_ready_to_track_or_skip(self, coll, particles, _necessary_attributes=[], keep_p0c_constant=True):
        '''Asserts that the engine is ready to track the given element and particles.'''
        self._assert_element(coll)

        missing_attributes = False
        for attr in _necessary_attributes:
            if not hasattr(coll, attr) or not getattr(coll, attr):
                missing_attributes = True

        # Elements can define when they need tracking (e.g. generic BDSIM elements have
        # no jaw); otherwise a fully open element is skipped.
        if hasattr(coll, '_should_track'):
            nothing_to_track = not coll._should_track()
        else:
            nothing_to_track = coll.jaw is None
        if (
            not coll.active
            or not coll._tracking
            or nothing_to_track
            or missing_attributes
        ):
            return False

        npart = particles._num_active_particles
        if npart == 0:
            return False
        if not isinstance(particles._buffer.context, xo.ContextCpu):
            self.stop()
            raise ValueError(f"{self.__class__.__name__} only supports CPU contexts!")

        if not self.interface.compiled:
            self.stop()
            raise RuntimeError(f"{self.__class__.__name__} interface not compiled! "
                                + f"Please compile the interface before tracking.")

        if not self.is_running():
            self.stop()
            raise RuntimeError(f"{self.__class__.__name__} not yet running!\nPlease do this "
                             + f"first, by calling xcoll.{self.__class__.__name__}.start().")

        self.assert_particle_ref()
        if abs(particles.mass0 - self.particle_ref.mass0) > 1e-3:
            # This should only happen at the start of the tracking.
            pdg_id = self.particle_ref.pdg_id[0]
            if self._masses is not None and abs(pdg_id) in self._masses:
                # The reference particle in the engine was updated to match the scattering code.
                # Match the particles object to it.
                new_mass = self.particle_ref.mass0
                old_energy0 = particles.energy0[0]
                particles.mass0 = new_mass
                if keep_p0c_constant:
                    particles._update_refs(p0c=particles.p0c[0])
                else:
                    particles._update_refs(energy0=old_energy0)
                assert np.isclose(particles.energy0[0]**2, particles.p0c[0]**2 + particles.mass0**2)
                assert np.isclose(particles.mass0, new_mass)
                # No need to update chi, delta, etc as they depend on the RATIO m0/m and this is unchanged.
                self._print(f"Warning: reference mass in particles object differs "
                          + f"from reference mass in engine. Overwritten by the latter.")
            else:
                # The reference particle in the engine was changed unintentionally
                self.stop()
                raise ValueError(f"Error in reference mass of `particles`: not in sync with "
                            + f"{self.name} reference particle!\nRebuild the particles object "
                            + f"using the {self.__class__.__name__} reference particle.")
        if abs(particles.q0 - self.particle_ref.q0) > 1e-3:
            self.stop()
            raise ValueError(f"Error in reference charge of `particles`: not in sync with "
                           + f"{self.name} reference particle!\nRebuild the particles object "
                           + f"using the {self.__class__.__name__} reference particle.")
        if not self._only_protons:
            if np.any([pdg_id == 0 for pdg_id in particles.pdg_id]):
                self.stop()
                raise ValueError("Some particles are missing the pdg_id!")
            if particles._num_active_particles + particles._num_lost_particles == particles._capacity \
            and not np.any(particles.particle_id != particles.parent_particle_id):
                # Only raise this error at the start, e.g. when no secondaries are present yet.
                # It will get caught later during tracking, which will provide a more logical error.
                self.stop()
                raise ValueError("Particles capacity equal to size! Please provide extra capacity "
                               + "for secondaries.")
        return True


    def clean(self, **kwargs):
        '''Cleans all input and output files generated by the engine.
        Use clean_all (default: False) to also delete generated input files.'''
        self.clean_input_files(**kwargs)
        self.clean_output_files(**kwargs)

    def clean_input_files(self, clean_all=False, **kwargs):
        kwargs = self._get_input_cwd_for_cleaning(**kwargs)
        files_to_delete = self._get_input_files_to_clean(**kwargs)
        if not clean_all:
            files_to_delete = [f for f in files_to_delete
                    if f not in self._all_input_files(kwargs['input_file'])]
        for f in files_to_delete:
            if f is not None and f.exists():
                if f.is_dir():
                    f.rmtree()
                else:
                    f.unlink()

    def clean_output_files(self, clean_all=False, **kwargs):
        kwargs = self._get_input_cwd_for_cleaning(**kwargs)
        files_to_delete = self._get_output_files_to_clean(**kwargs)
        if not clean_all:
            files_to_delete = [f for f in files_to_delete
                    if f not in self._all_input_files(kwargs['input_file'])]
        for f in files_to_delete:
            if f is not None and f.exists():
                if f.is_dir():
                    f.rmtree()
                else:
                    f.unlink()


    # =======================
    # === Private Methods ===
    # =======================

    # For all the engine fields, they can either be set in advance on the engine,
    # or they can be set when the engine is started. In the latter case, the values
    # are temporary and the original will be restored when the engine is stopped.

    def _set_property(self, prop, kwargs):
        val = kwargs.pop(prop, None)
        if val is not None:
            # We only need to update the property when it is not None
            setattr(self, f'_old_{prop}', getattr(self, prop))
            setattr(self, prop, val)

    def _set_engine_properties(self, **kwargs):
        # We need to set the following properties first as they are needed by the others
        self._set_property('verbose', kwargs)
        self._set_property('line', kwargs)
        # The following properties have a specific logic
        self._use_seed(kwargs.pop('seed', None))
        self._use_particle_ref(kwargs.pop('particle_ref', None))
        self._sync_line_particle_ref()
        self._get_elements(kwargs.pop('elements', None), kwargs.pop('names', None))
        self._set_cwd(kwargs.pop('cwd', None))
        # We store all physics settings raw to avoid losing dynamic defaults
        self._old_physics_settings = self._physics_settings._get_raw_settings()
        for ff in self._physics_settings.all_flags:
            if ff in kwargs:
                val = kwargs.pop(ff)
                setattr(self, ff, val)
        return kwargs

    def _restore_engine_properties(self, clean=False):
        # Restore caller-owned temporary particle_ref in place.
        if hasattr(self, '_temporary_particle_ref'):
            _overwrite_particles(
                self._temporary_particle_ref,
                self._temporary_particle_ref_snapshot,
            )
            del self._temporary_particle_ref
            del self._temporary_particle_ref_snapshot
        # Reset particle_ref in the line
        if hasattr(self, '_old_line_particle_ref'):
            self.line.particle_ref = self._old_line_particle_ref
            del self._old_line_particle_ref
        # The following properties have a specific logic
        self._reactivate_elements()
        self._reset_cwd(clean=clean)
        # Reset physics settings
        if hasattr(self, '_old_physics_settings'):
            self._physics_settings._set_raw_settings(
                self._old_physics_settings
            )
            del self._old_physics_settings
        # Reset all other properties
        self_attributes = self.__dict__.copy()
        for kk, vv in self_attributes.items():
            if kk.startswith('_old_'):
                prop = kk[5:]
                setattr(self, prop, vv)
                delattr(self, kk)
        self._input_file = None
        self._element_dict = {}

    def _use_seed(self, seed=None):
        if seed is None:
            if self.seed is None:
                self._old_seed = self.seed
                rng = np.random.default_rng()
                if self._int32:
                    self.seed = rng.integers(0, int(2**31)) # 32-bit signed
                else:
                    self.seed = rng.integers(0, int(2**63)) # 64-bit signed
        else:
            self._old_seed = self.seed
            self.seed = seed
        self._print(f"Using seed {self.seed}.")

    def _resolve_particle_ref(self, particle_ref):
        if isinstance(particle_ref, xt.line.LineParticleRef):
            particle_ref = particle_ref._resolved
        return particle_ref

    def _use_particle_ref(self, particle_ref=None, keep_p0c_constant=True):
        # Prefer: provided particle_ref > existing particle_ref > particle_ref from line
        source_ref = None
        if particle_ref is not None:
            # Snapshot the persistent engine reference.
            current_ref = self.particle_ref
            self._old_particle_ref = (
                 None if current_ref is None else current_ref.copy()
            )
            source_ref = self._resolve_particle_ref(particle_ref)
        elif self.particle_ref is None:
            if self.line is None or not hasattr(self.line, 'particle_ref') \
            or self.line.particle_ref is None:
                raise ValueError("Need to provide either a line with a reference "
                               + "particle, or `particle_ref`.")
            self._old_particle_ref = None
            source_ref = self._resolve_particle_ref(self.line.particle_ref)

        # If the reference originates outside the engine, snapshot the
        # external object itself. It is updated while the engine is running
        # and restored in place when the engine stops.
        if source_ref is not None:
            self._temporary_particle_ref = source_ref
            self._temporary_particle_ref_snapshot = source_ref.copy()
            self.particle_ref = source_ref

        self._print(f"Using {pdg.get_name_from_pdg_id(self.particle_ref.pdg_id[0])} "
                  + f"with momentum {self.particle_ref.p0c[0]/1.e9:.1f} GeV.")

        if self._masses is not None:
            mass = self.particle_ref.mass0
            pdg_id = self.particle_ref.pdg_id[0]
            if abs(pdg_id) in self._masses:
                new_mass = self._masses[abs(pdg_id)]
                if abs(mass-new_mass)/mass > 1.e-12:
                    old_energy0 = self.particle_ref.energy0[0]
                    self.particle_ref.mass0 = new_mass
                    if keep_p0c_constant:
                        self.particle_ref._update_refs(p0c=self.particle_ref.p0c[0])
                    else:
                        self.particle_ref._update_refs(energy0=old_energy0)
                    assert np.isclose(
                        self.particle_ref.energy0[0]**2,
                        self.particle_ref.p0c[0]**2
                        + self.particle_ref.mass0**2
                    )
                    assert np.isclose(self.particle_ref.mass0, new_mass)
                    self._print(f"Warning: given mass of {mass} eV for "
                            + f"{pdg.get_name_from_pdg_id(pdg_id)} differs from {self.name} "
                            + f"mass of {new_mass} eV.\nReference particle mass is "
                            + f"overwritten by the latter.")
            else:
                self._print(f"Warning: No {self.name} reference mass known for particle "
                        + f"{pdg.get_name_from_pdg_id(pdg_id)}!\nIf the reference mass "
                        + f"provided ({mass} eV) differs from the one used internally "
                        + f"by {self.name}, differences in energy might be observed.\nOnce "
                        + f"the {self.name} reference mass is known, contact the devs to "
                        + f"input it in the code.")

        # Propagate all backend normalisations back into the external
        # source while the engine is running.
        if hasattr(self, "_temporary_particle_ref"):
            _overwrite_particles(
                self._temporary_particle_ref,
                self.particle_ref,
            )

    def _sync_line_particle_ref(self):
        if self.line is None:
            return
        if self.line.particle_ref is None:
            return
        line_ref = self._resolve_particle_ref(self.line.particle_ref)
        if not deep_equal(line_ref.to_dict(), self.particle_ref.to_dict()):
            self._print("Found different reference particle in line. "
                        "Temporarily overwritten.")
            # Preserve the exact Xtrack binding. This can be a Particles
            # object or a named particle reference.
            self._old_line_particle_ref = self.line._particle_ref
            self.line.particle_ref = self.particle_ref


    def _get_new_element_name(self):
        name = f"{self.name}_el_{self._element_index}"
        self._element_index += 1
        return name

    def _assert_element(self, element):
        if not isinstance(element, self._element_classes):
            name = element.name if hasattr(element, 'name') else str(element)
            raise ValueError(f"Element {name} is not a "
                            + ", or a ".join([c.__name__ for c in self._element_classes])
                            + ".")

    def _get_elements(self, elements=None, names=None):
        if elements is not None and (not hasattr(elements, '__iter__') or isinstance(elements, str)):
            elements = [elements]
        if names is not None and (not hasattr(names, '__iter__') or isinstance(names, str)):
            names = [names]
        if self.line is None:
            if elements is None:
                raise ValueError("Need to provide either `line` or `elements`.")
            for ee in elements:
                self._assert_element(ee)
            explicit_names = names is not None
            if names is None:
                names = []
                for ee in elements:
                    if hasattr(ee, 'name') and ee.name:
                        names.append(ee.name)
                    else:
                        names.append(self._get_new_element_name())
            elif len(names) != len(elements):
                raise ValueError(
                    "Length of `elements` and `names` doesn't match."
                )
            # Validate before changing element names or active state.
            if len(set(names)) != len(names):
                raise ValueError(
                    f"Duplicate names found in {self.name} elements: "
                    f"{names}. Please provide unique names for each "
                    "element."
                )
            # Only now mutate element names.
            for element, name in zip(elements, names):
                if hasattr(element, "name"):
                    if explicit_names and element.name != name:
                        self._print(f"Warning: Element name "
                                    f"{element.name} changed to {name}.")
                    element.name = name
        else:
            if elements is not None:
                raise ValueError("Cannot provide both `line` and `elements`.")
            if names is None:
                tt = self.line.get_table()
                names = []
                for cc in self._element_classes:
                    ttcc = tt.rows.match(element_type=cc.__name__)
                    names += list(ttcc.name)
                elements = [self.line.get(nn) for nn in names]
            else:
                elements = [self.line.get(nn) for nn in names]
            for ee in elements:
                self._assert_element(ee)
            # Still before deactivation or other mutation.
            if len(set(names)) != len(names):
                raise ValueError(
                    f"Duplicate names found in {self.name} elements: "
                    f"{names}. Please provide unique names for each "
                    "element."
                )

        this_names = []
        this_elements = []
        for ee, name in zip(elements, names):
            # As in assert_ready_to_track_or_skip: elements can define when they need
            # tracking (e.g. generic BDSIM elements have no jaw)
            if hasattr(ee, '_should_track'):
                nothing_to_track = not ee._should_track()
            else:
                nothing_to_track = ee.jaw is None
            if nothing_to_track:
                self._print(f"Warning: Jaw not set for {name}. Ignoring.")
                self._deactivate_element(ee)
            elif not ee.active:
                self._print(f"Warning: Element {name} is not active. Ignoring.")
                self._deactivate_element(ee)
            else:
                this_names.append(name)
                this_elements.append(ee)
        if len(this_elements) == 0:
            raise ValueError(f"No active {self.name} elements found!")
        self._element_dict = dict(zip(this_names, this_elements))

    def _deactivate_element(self, el):
        self._deactivated_elements[el.name] = [el, el.active]
        if hasattr(el, 'active'):
            el.active = False
        self._remove_element(el)

    def _reactivate_elements(self):
        names = list(self._deactivated_elements.keys())
        for name in names:
            ee, was_active = self._deactivated_elements.pop(name)
            self._restore_element(ee)
            if hasattr(ee, 'active'):
                ee.active = was_active


    def _set_cwd(self, cwd=None):
        if self._uses_run_folder:
            if cwd is not None:
                cwd = FsPath(cwd).expanduser().resolve()
                if cwd.exists() and cwd != FsPath.cwd():
                    # Check if the folder already exists
                    # If the specified folder is the current one, we do not need to rename
                    i = 0
                    while (cwd.parent / f'{cwd.name}_{i:0>4}').exists():
                        i += 1
                        if i > 9999:
                            raise ValueError(f"Too many folders with the same "
                                           + f"name {cwd}!")
                    cwd = cwd.parent / f'{cwd.name}_{i:0>4}'
            else:
                ran_str = ranID(only_alphanumeric=True)
                cwd = FsPath.cwd() / f'{self.name}_run_{ran_str}'
            self._cwd = cwd
            cwd.mkdir(parents=True, exist_ok=True)
            # self._old_cwd = FsPath.cwd()
            # os.chdir(cwd)

    def _reset_cwd(self, clean=False):
        if clean and self.cwd is not None and self.cwd != FsPath.cwd():
            try:
                # Only works if the folder is empty
                self.cwd.rmdir()
            except:
                self._print(f"Warning: Failed to remove temporary folder "
                            + f"{self.cwd}.")
        self._cwd = None

    def _use_input_file(self, input_file=None, **kwargs):
        if self._uses_input_file:
            if input_file is None:
                input_file, kwargs = self._generate_input_file(**kwargs)
            if not hasattr(input_file, '__iter__') or isinstance(input_file, (str,Path)):
                # Some engines might need multiple input files (like Fluka)
                input_file = [input_file]
            input_file = [FsPath(f).expanduser().resolve() for f in input_file]
            new_files = []
            for file in input_file:
                if not file.exists():
                    raise ValueError(f"Input file {file.as_posix()} not found!")
                if file.parent != self.cwd and self._uses_run_folder:
                    if self.cwd is None:
                        raise ValueError("Cannot copy input file to working directory: "
                                       + "working directory not set!")
                    file.copy_to(self.cwd, method='mount')
                    new_files.append(self.cwd / file.name)
                else:
                    new_files.append(file)
            self._input_file = new_files if self._multiple_input_files else new_files[0]
            self._match_input_file()
        return kwargs

    def _get_input_cwd_for_cleaning(self, **kwargs):
        # Get the input file and the cwd
        input_file = kwargs.get('input_file', None)
        cwd = kwargs.get('cwd', None)
        if input_file is None:
            if self.input_file is not None:
                input_file = self.input_file
            if cwd is None and self.cwd is not None:
                cwd = self.cwd
        else:
            if not hasattr(input_file, '__iter__') or isinstance(input_file, (str,Path)):
                input_file = [input_file]
            input_file = [FsPath(ff) for ff in input_file]
            if cwd is None:
                cwd = input_file[0].parent
            if len(input_file) == 1:
                input_file = input_file[0]
        kwargs['input_file'] = input_file
        if self._uses_run_folder:
            kwargs['cwd'] = cwd
        else:
            kwargs['cwd'] = FsPath.cwd()
        return kwargs


    # =================================================
    # === Methods to be overwritten by child engine ===
    # =================================================

    def _start_engine(self, **kwargs):
        raise NotImplementedError(f"Need to implement `_start_engine` for "
                                   + f"{self.__class__.__name__}!")

    def _stop_engine(self, **kwargs):
        raise NotImplementedError(f"Need to implement `_stop_engine` for "
                                   + f"{self.__class__.__name__}!")

    def _is_running(self, **kwargs):
        raise NotImplementedError(f"Need to implement `_is_running` for "
                                   + f"{self.__class__.__name__}!")

    def _match_input_file(self, **kwargs):
        if self._uses_input_file:
            raise NotImplementedError(f"Need to implement `_match_input_file` for "
                                   + f"{self.__class__.__name__}!")

    def _generate_input_file(self, **kwargs):
        if self._uses_input_file:
            raise NotImplementedError("Need to implement `_generate_input_file` for "
                                   + f"{self.__class__.__name__}!")


    # ============================================================
    # === Methods to be optionally overwritten by child engine ===
    # ============================================================

    def _get_input_files_to_clean(self, input_file=None, cwd=None, clean_all=False, **kwargs):
        return []

    def _get_output_files_to_clean(self, input_file=None, cwd=None, clean_all=False, **kwargs):
        return []

    def _all_input_files(self, input_file=None):
        if self._uses_input_file:
            if not self._multiple_input_files:
                return [self._input_file]
            else:
                raise NotImplementedError(f"Need to implement `_all_input_files` for "
                                    + f"{self.__class__.__name__}!")
        else:
            return []

    def _remove_element(self, el):
        pass

    def _restore_element(self, el):
        pass

    def _pre_start(self, **kwargs):
        return kwargs

    def _pre_input(self, **kwargs):
        # Do some preparations before creating the input file if needed
        return kwargs

    def _reset_engine_settings(self):
        pass


def _overwrite_particles(target, source):
    """Overwrite all Xobject data in `target` with a copy of `source`.
    The Python identity of `target` is preserved.
    """
    source_copy = source.copy(_context=target._buffer.context)
    target._reinit_from_xobject(source_copy._xobject)
