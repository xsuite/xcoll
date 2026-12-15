# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2025                  #
# ######################################### #

import gc
import warnings
import numpy as np
from numbers import Number

import xobjects as xo

from .rpyc import launch_rpyc_with_port # remove after geant4 bugfix
from .bdsim_config import create_bdsim_config_file, get_collimators_from_input_file
from ..geant4.reference_masses import geant4_masses_src
from ..engine import BaseEngine
from ...general import _pkg_root


class BdsimEngine(BaseEngine):

    _xofields = BaseEngine._xofields #| {
    #     'random_freeze_state':         xo.Int64,  # to be implemented; number of randoms already sampled, such that this can be taken up again later
    # }

    _int32 = True
    _uses_input_file = True
    _uses_run_folder = True
    # These cannot (yet) be set on the BDSIM interface. The relative_energy_cut
    # is supported, and is taken from the (common) physics settings.
    _physics_settings_veto_list = [
        'hadron_lower_momentum_cut',
        'photon_lower_momentum_cut',
        'electron_lower_momentum_cut',
        'include_showers',
        'include_single_coulomb',
        'include_multiple_coulomb',
        'include_elastic',
        'include_inelastic',
        'include_ionisation_fluctuations',
        'include_pair_production',
        'include_bremsstrahlung'
    ]

    _depends_on = [BaseEngine]

    _extra_c_sources = [geant4_masses_src]

    def __init__(self, **kwargs):
        # Set element classes dynamically
        from ...beam_elements import BdsimElement, BdsimCollimator, BdsimCrystal
        self.__class__._element_classes = (BdsimElement, BdsimCollimator, BdsimCrystal)
        # Initialise geant4-only defaults
        self._link = None
        self._link_ids = None
        self._server = None # remove after geant4 bugfix
        self._conn = None # remove after geant4 bugfix
        super().__init__(**kwargs)
        self._already_started = False
        # Set default values for new properties
        self.reentry_protection_enabled = None
        self.verbosity = None


    # ======================
    # === New Properties ===
    # ======================

    @property
    def verbosity(self):
        """Printout level during tracking (separate from `verbose`, which is
        about starting and stopping the engine):
        0: silent (default)
        1: one line per element tracked in BDSIM (number of particles, name,
           material, type, length, jaw)
        2: as 1, plus the result (survived, lost, secondaries created)
        Can be passed to `start()` or set at any time."""
        return self._verbosity

    @verbosity.setter
    def verbosity(self, val):
        if val is None:
            val = 0
        if isinstance(val, bool):
            val = int(val)
        if not isinstance(val, Number) or val < 0 or int(val) != val:
            self.stop()
            raise ValueError("`verbosity` has to be a non-negative integer!")
        self._verbosity = int(val)

    @property
    def reentry_protection_enabled(self):
        return self._reentry_protection_enabled

    @reentry_protection_enabled.setter
    def reentry_protection_enabled(self, val):
        if val is False:
            print("Warning: Disabling re-entry protection can lead to crashes!")
            print("         Only disable if you know what you are doing.")
        elif val is None:
            try:
                import rpyc
            except ImportError as e:
                val = False
            else:
                val = True
        elif not isinstance(val, bool):
            self.stop()
            raise ValueError("`reentry_protection_enabled` has to be a boolean!")
        self._reentry_protection_enabled = val

    # ============================
    # === Overwrite Properties ===
    # ============================

    @property
    def capacity(self):
        return None  # Geant4 capacity is dynamic

    @property
    def relative_capacity(self):
        return None  # Geant4 capacity is dynamic

    # =================================
    # === Base methods to overwrite ===
    # =================================

    def _set_engine_properties(self, **kwargs):
        # relative_energy_cut is a physics setting, set by the base class
        kwargs = super()._set_engine_properties(**kwargs)
        self._set_property('reentry_protection_enabled', kwargs)
        self._set_property('verbosity', kwargs)
        return kwargs

    def _reset_engine_settings(self):
        self.reentry_protection_enabled = None
        self.verbosity = None

    def _pre_input(self, **kwargs):
        coll_id = 1
        for el in self._element_dict.values():
            el.geant4_id = f'XcollG4.{coll_id}'  # TODO: will be provided by new BDSIM interface
            coll_id += 1
        return kwargs

    def _generate_input_file(self, **kwargs):
        input_file, kwargs = create_bdsim_config_file(element_dict=self._element_dict,
                                particle_ref=self.particle_ref, verbose=self.verbose,
                                cwd=self.cwd, **kwargs)
        # The only thing left in kwargs are parameters to start the engine
        return input_file, kwargs

    def _warn_neutral_particles(self):
        # TODO: the BDSIM link does not return neutral particles yet (it drops them
        #       before they reach xcoll), so they can't be returned as for Geant4/FLUKA
        ps = self._physics_settings
        requested = [ff for ff in ps._neutral_only_return_leaf_flags if getattr(ps, ff)]
        if ps.return_neutral:
            requested = ['return_neutral'] + requested
        if requested:
            warnings.warn(f"The BDSIM engine does not return neutral particles yet, but "
                          f"{', '.join(requested)} is requested: these particles will not be "
                          f"returned, and their energy is counted as deposited by their "
                          f"parent (or as its ionisation loss, if the parent survives).",
                          UserWarning, stacklevel=3)

    def _start_engine(self, **kwargs):
        # Refuse a BDSIM build without the link changes xcoll relies on (checked in this
        # process, before anything is started; the rpyc server uses the same environment)
        self.interface.assert_link_api_version()
        self._warn_neutral_particles()

        # --- create the BDSIM link interface ---
        # Reference kinetic energy, in CLHEP internal units (MeV): eV -> MeV
        Ekin = (self.particle_ref.energy0[0] - self.particle_ref.mass0) * 1.e-6

        # Charge of the reference particle. For ions this must be given explicitly:
        # the link default (1) would build e.g. a fully stripped ion as a 1+ ion
        # (with Z-1 electrons, also in its mass).
        from xtrack.particles.pdg import is_ion
        if is_ion(int(self.particle_ref.pdg_id[0])):
            ion_charge = int(round(float(self.particle_ref.q0)))
        else:
            ion_charge = 1   # not used for non-ions
        link_kwargs = dict(input_file=self.input_file.as_posix(),
                           reference_pdg=int(self.particle_ref.pdg_id[0]),
                           reference_ekin=float(Ekin),
                           relative_energy_cut=float(self._physics_settings.relative_energy_cut),
                           reference_ion_charge=ion_charge,
                           seed=int(self.seed),
                           batch_mode=True)

        if self.reentry_protection_enabled:
            # BDSIM (Geant4) can only be initialised once per process, so it is run
            # in a separate process (an rpyc server), one per start of the engine
            self._start_server(**link_kwargs)
        else:
            if self._already_started:
                # GetInstance is a singleton; Geant4 can't re-initialize in one process
                self.stop(clean=True)
                raise RuntimeError("Cannot restart BDSIM engine in non-reentry-safe mode. "
                                 + "Please exit this Python process. Do pip install rpyc "
                                 + "to avoid this limitation.")
            from .engine_server import BDSIMServer
            self._link = BDSIMServer()   # same interface, but in this process
            try:
                self._link.start(**link_kwargs)
            except (ModuleNotFoundError, ImportError) as error:
                self.stop(clean=True)
                self._warn(error)
                return
        self._link_ids = {}   # {name: BDSIM link integer}, reset every run

        # Install the elements, if any were given
        if self._element_dict:
            for el in self._element_dict.values():
                self._install_element(el)

        self._already_started = True

    def _start_server(self, **link_kwargs):
        try:
            import rpyc
        except (ModuleNotFoundError, ImportError) as e:
            self.stop(clean=True)
            raise ImportError("Failed to import rpyc. Cannot connect to BDSIM.") from e
        import sys
        import json
        self._server, port = launch_rpyc_with_port(log_path=self.cwd / "rpyc.log",
                                                   cwd=self.cwd.as_posix())
        self._conn = rpyc.classic.connect('localhost', port=port)
        self._conn._config['sync_request_timeout'] = 1240 # Set timeout to 1240 seconds
        # Same module search path as here (finds bdsim, numpy, ...), plus the server module
        server_path = [(_pkg_root / "scattering_routines" / "bdsim").as_posix(), *sys.path]
        self._conn.execute('import sys, json')
        self._conn.execute(f'sys.path[:0] = json.loads({json.dumps(json.dumps(server_path))})')
        self._conn.execute('import engine_server')
        self._link = self._conn.namespace['engine_server'].BDSIMServer()
        try:
            self._link.start(**link_kwargs)
        except Exception:
            self.stop(clean=True)
            raise

    def install(self, element):
        """Install an element into the running BDSIM engine.

        Parameters
        ----------
        element : BdsimElement, BdsimCollimator, BdsimCrystal, or bdsim.Element
            The element to install. An xcoll element that is not yet known to the
            engine is registered (and gets a geant4_id). Note that materials of
            late-installed elements must be known to BDSIM (i.e. Geant4/BDSIM
            predefined, or defined in the input file at start).
            A raw `bdsim.Element` is installed as-is, but cannot be tracked through
            from a line (wrap it in a `BdsimElement` instead). This is only possible
            without re-entry protection, as it cannot be passed to the BDSIM process.
        """
        if not self.is_running():
            raise RuntimeError("Cannot install: BDSIM engine is not running. "
                               "Call start() first.")

        # A ready-made BDSIM Element: the user has set everything themselves,
        # so hand it straight to BDSIM without xcoll's geometry translation.
        if type(element).__name__ == 'Element' and type(element).__module__.startswith('bdsim'):
            if self.reentry_protection_enabled:
                raise TypeError("A raw `bdsim.Element` cannot be installed with re-entry "
                              + "protection enabled (BDSIM runs in a separate process). "
                              + "Use a `BdsimElement` with `bdsim_type` and `bdsim_params` "
                              + "instead.")
            link_id = self._link.bdsim.AddLinkElement(element)
            self._link_ids[element.name] = link_id
            return

        # An xcoll element: translate and install via the internal helper.
        if isinstance(element, self._element_classes):
            if element.name not in self._element_dict:
                used = [int(str(ee.geant4_id).strip().split('.')[-1])
                        for ee in self._element_dict.values()
                        if str(ee.geant4_id).strip().startswith('XcollG4.')]
                with element.__class__._in_constructor(element):
                    element.geant4_id = f'XcollG4.{max(used, default=0) + 1}'
                self._element_dict[element.name] = element
            self._install_element(element)
            return

        raise TypeError(f"Cannot install object of type {type(element).__name__}.")

    def _install_element(self, el):
        if self._link is None:
            raise RuntimeError("Cannot install element: BDSIM engine is not running. Call start() first.")
        if el.geant4_id in self._link_ids:
            self._print(f"Element {el.geant4_id} already installed. Skipping...")
            return
        try:
            spec = el._to_bdsim_element()
        except Exception:
            self.stop(clean=True)
            raise
        # Note: if BDSIM fails to construct the component, it silently replaces it
        # by a drift (see BDSLinkDetectorConstruction::AddLinkElement). Check the
        # BDSIM output for "Replacing component ... with drift".
        link_id = self._link.add_element(spec.to_json())
        self._link_ids[el.geant4_id] = link_id

    def _stop_engine(self, **kwargs):
        self._link = None
        self._link_ids = {}
        if getattr(self, '_conn', None) is not None:
            try:
                self._conn.close()
            except Exception:
                pass
            self._conn = None
        if getattr(self, '_server', None) is not None:
            self._server.terminate()
            try:
                self._server.wait(timeout=10)
            except Exception:
                self._server.kill()
            self._server = None
        gc.collect()
        return kwargs

    def _is_running(self):
        return self._link is not None

    def _get_input_files_to_clean(self, input_file, cwd, **kwargs):
        if cwd is None or input_file is None:
            return []
        return [cwd / input_file]

    def _get_output_files_to_clean(self, input_file, cwd, **kwargs):
        if cwd is None:
            return []
        files_to_delete = ['rpyc.log', 'geant4.out', 'geant4.err',
                           'engine.out', 'engine.err', 'root.out',
                           'root.err']
        return [cwd / f for f in files_to_delete]

    def _match_input_file(self):
        # Read the elements in the input file and compare to the elements in the engine,
        # overwriting parameters where necessary
        from ...beam_elements import BdsimCollimator
        input_dict = get_collimators_from_input_file(self.input_file)
        for name in input_dict:
            if name not in self._element_dict:
                self.stop()
                raise ValueError(f"Element {name} in input file not found in engine!")
        for name, ee in self._element_dict.items():
            if name not in input_dict:
                self._print(f"Warning: {ee.__class__.__name__} {name} not in BDSIM input file! "
                          + f"Maybe it was fully open. Deactivated")
                self._deactivate_element(ee)
                continue
            self._assert_element(ee)
            vals = input_dict[name]
            if 'type' in vals and vals['type'] != ee.__class__.__name__:
                self.stop()
                raise ValueError(f"Element {name} is a {ee.__class__.__name__} in the line, "
                               + f"but a {vals['type']} in the input file!")
            ee.geant4_id = vals['geant4_id']
            if not np.isclose(ee.length, vals['length'], atol=1e-9):
                self._print(f"Warning: Length of {name} differs from input file "
                        + f"({ee.length} vs {vals['length']})! Overwritten.")
                ee.length = vals['length']
            mat = vals.get('material', None)
            ee_mat = getattr(ee, 'material', None)
            if (ee_mat is None) != (mat is None) or (ee_mat is not None
            and ee_mat.geant4_name != mat and ee_mat.name != mat):
                self.stop()
                raise ValueError(f"Material of {name} differs from input file "
                            + f"({None if ee_mat is None else (ee_mat.geant4_name or ee_mat.name)} "
                            + f"vs {mat})!")
            if isinstance(ee, BdsimCollimator):
                self._match_collimator(name, ee, vals)
            else:
                self._match_generic(name, ee, vals)

    def _match_generic(self, name, ee, vals):
        # Compare all remaining header values; overwrite (with a warning) where different
        current = ee._bdsim_header()
        for key, val in vals.items():
            if key in ['type', 'geant4_id', 'length', 'material']:
                continue
            if key not in current:
                self.stop()
                raise ValueError(f"Unknown parameter {key} for {name} in input file!")
            cur = current[key]
            if isinstance(val, Number) and isinstance(cur, Number):
                same = np.isclose(cur, val, atol=1e-9)
            else:
                same = cur == val
            if not same:
                self._print(f"Warning: {key} of {name} differs from input file "
                          + f"({cur} vs {val})! Overwritten.")
                setattr(ee, key, val)

    def _match_collimator(self, name, ee, vals):
        if not np.isclose(ee.angle, vals['angle'], atol=1e-9):
            self._print(f"Warning: Angle of {name} differs from input file "
                    + f"({ee.angle} vs {vals['angle']})! Overwritten.")
            ee.angle = vals['angle']
        jaw = vals['jaw']
        if jaw is not None and not hasattr(jaw, '__iter__'):
            jaw = [jaw, -jaw]
        if jaw is None or (jaw[0] is None and jaw[1] is None):
            ee.jaw = None
        else:
            if jaw[0] is None:
                if ee.side != 'right':
                    self._print(f"Warning: {name} is right-sided in the input file, "
                            + "but not in the line! Overwritten by the former.")
                    ee.side = 'right'
            elif ee.jaw_L is None or not np.isclose(ee.jaw_L, jaw[0], atol=1e-9):
                self._print(f"Warning: Jaw_L of {name} differs from input file "
                        + f"({ee.jaw_L} vs {jaw[0]})! Overwritten.")
                ee.jaw_L = jaw[0]
            if jaw[1] is None:
                if ee.side != 'left':
                    self._print(f"Warning: {name} is left-sided in the input file, "
                            + f"but not in the line! Overwritten by the former.")
                    ee.side = 'left'
            elif ee.jaw_R is None or not np.isclose(ee.jaw_R, jaw[1], atol=1e-9):
                self._print(f"Warning: Jaw_R of {name} differs from input file "
                        + f"({ee.jaw_R} vs {jaw[1]})! Overwritten.")
                ee.jaw_R = jaw[1]
        tilt = vals['tilt']
        if not hasattr(tilt, '__iter__'):
            tilt = [tilt, -tilt]
        if ee.side != 'right' and not np.isclose(ee.tilt_L, tilt[0], atol=1e-9):
            self._print(f"Warning: Tilt_L of {name} differs from input file "
                    + f"({ee.tilt_L} vs {tilt[0]})! Overwritten.")
            ee.tilt_L = tilt[0]
        if ee.side != 'left' and not np.isclose(ee.tilt_R, tilt[1], atol=1e-9):
            self._print(f"Warning: Tilt_R of {name} differs from input file "
                    + f"({ee.tilt_R} vs {tilt[1]})! Overwritten.")
            ee.tilt_R = tilt[1]
