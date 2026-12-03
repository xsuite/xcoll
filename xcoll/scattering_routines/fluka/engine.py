# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2025.                 #
# ######################################### #

import socket
import numpy as np
from time import sleep
from numbers import Number
from subprocess import run, PIPE, Popen

import xobjects as xo
import xtrack.particles.pdg as pdg

from .environment import format_fluka_float
from .reference_masses import fluka_masses_src
from ..engine import BaseEngine
from ...xaux import FsPath


network_file = "network.nfo"
fluka_log    = "fluka.log"
server_log   = "rfluka.log"
pyfluka_log  = "pyfluka.log"

# FLUKA aborts ("increase MPPBUN") when a particle with a FLUKA id above this enters a jaw:
# PARAMETER (MPPBUN = 100000) in fluka_coupling/fluka/mgdraw.f (arrays per particle id, in BXDRAW).
# BXDRAW is only called when the input has a USERDUMP card, which Xcoll writes only for touches: the
# limit only applies with touches. Xcoll sends the particle id + 1, and FLUKA secondaries get ids
# above the primaries, so the primaries should leave room for them.
FLUKA_MAX_PARTICLE_ID = 100_000


class FlukaEngine(BaseEngine):
    _xofields = {**BaseEngine._xofields,
        '_network_port':      xo.Int64,
        '_timeout_sec':       xo.Int32,
        '_max_particle_id':   xo.Int64,
        '_minimum_free_length_fortran_array': xo.UInt32,
        '_relative_length_fortran_array':     xo.UInt32,
    }

    _int32 = True
    _uses_input_file = True
    _uses_run_folder = True
    _multiple_input_files = True
    _physics_settings_veto_list = ['relative_energy_cut']

    _depends_on = [BaseEngine]

    _extra_c_sources = [fluka_masses_src]

    def __init__(self, **kwargs):
        # Set element classes dynamically
        from ...beam_elements import FlukaCollimator, FlukaCrystal
        self.__class__._element_classes = (FlukaCollimator, FlukaCrystal)
        # Initialise fluka-only defaults
        self._log = None
        self._log_fid = None
        self.server_pid = None
        self._network_nfo = None
        self._server_process = None
        self._flukaio_connected = False
        self._flukaio = None
        self._flukaio_beta0 = None
        self._backend = None       # None: use the default from the interface (FLUKA config)
        self._rfluka_warning_given = False
        self._touches = False      # touches requested: the MPPBUN particle-id limit applies
        kwargs.setdefault('_timeout_sec', 36000)
        kwargs.setdefault('_network_port', -1)
        kwargs.setdefault('_max_particle_id', -1)
        super().__init__(**kwargs)
        self.minimum_free_length_fortran_array = None
        self.relative_length_fortran_array = None


    # ======================
    # === New Properties ===
    # ======================

    @property
    def minimum_free_length_fortran_array(self):
        return int(self._minimum_free_length_fortran_array)

    @minimum_free_length_fortran_array.setter
    def minimum_free_length_fortran_array(self, val):
        if val is None or val == 0:
            val = 50
        elif not isinstance(val, Number) or val <= 0:
            raise ValueError("`minimum_free_length_fortran_array` has to be a "
                             "strictly positive integer!")
        self._minimum_free_length_fortran_array = int(val)

    @property
    def relative_length_fortran_array(self):
        if self._relative_length_fortran_array == 0:
            return None
        else:
            return int(self._relative_length_fortran_array)

    @relative_length_fortran_array.setter
    def relative_length_fortran_array(self, val):
        if val is None:
            val = 0
        elif not isinstance(val, Number) or val <= 1:
            raise ValueError("`relative_length_fortran_array` has to be a "
                             "positive integer larger than 1!")
        self._relative_length_fortran_array = int(val)

    @property
    def backend(self):
        """How Xcoll talks to the FLUKA server: 'python' (pure-Python FlukaIO
        client) or 'fortran' (the compiled pyflukaf module). Defaults to the FLUKA config."""
        if self._backend is None:
            import xcoll as xc
            return xc.fluka.interface.backend
        return self._backend

    @backend.setter
    def backend(self, val):
        if val is not None and val not in ('python', 'fortran'):
            raise ValueError("`backend` has to be 'python' or 'fortran'!")
        if self._flukaio_connected and val != self.backend:
            raise RuntimeError("Cannot change the backend while connected to FLUKA. "
                             + "Stop the engine first.")
        self._backend = val

    @property
    def network_port(self):
        return self._network_port

    @property
    def timeout_sec(self):
        return self._timeout_sec

    @timeout_sec.setter
    def timeout_sec(self, val):
        if val is None:
            val = 36000
        if not isinstance(val, Number) or val <= 60:
            raise ValueError("`timeout_sec` has to be a positive integer "
                             "larger than 60!")
        self._timeout_sec = val

    @property
    def max_particle_id(self):
        return self._max_particle_id


    # ============================
    # === Overwrite Properties ===
    # ============================

    @property
    def seed(self):
        return BaseEngine.seed.fget(self)

    @seed.setter
    def seed(self, val):
        BaseEngine.seed.fset(self, val)
        if self._seed >= 9.e8:   # FLUKA only accepts 8 digits
            self._seed = int(self._seed / 4.77219)

    @seed.deleter
    def seed(self):
        return BaseEngine.seed.fdel(self)


    # ======================
    # === Public methods ===
    # ======================

    def init_tracking(self, max_particle_id):
        if self._tracking_initialised == False:
            if self._touches and max_particle_id > FLUKA_MAX_PARTICLE_ID:
                raise ValueError(f"max_particle_id = {max_particle_id:,} is above the FLUKA limit of "
                               + f"{FLUKA_MAX_PARTICLE_ID:,} (MPPBUN in mgdraw.f). Track fewer "
                               + "particles per job.")
            self.assert_particle_ref()
            _, A0, Z0, name = pdg.get_properties_from_pdg_id(self.particle_ref.pdg_id[0], long_name=True)
            # FLUKA expects units of MeV
            E0 = self.particle_ref.energy0[0] / 1.e6
            p0c = self.particle_ref.p0c[0] / 1.e6
            m0 = self.particle_ref.mass0 / 1.e6
            q0 = abs(self.particle_ref.q0)
            self._print(f"Setting max_particle_id to {max_particle_id}, "
                      + f"and reference particle to {name} with mass {m0} MeV "
                      + f"and momentum {p0c} MeV.")
            if self.backend == 'python':
                # Same units and operation order as fluka_set_synch_part in mod_fluka.f90
                p0c_GeV = p0c * 1.e-3
                E0_GeV = E0 * 1.e-3
                self._flukaio_beta0 = p0c_GeV / E0_GeV
                self._flukaio.send_npart(max_particle_id)
                self._flukaio.send_brho(p0c_GeV / q0)
            else:
                try:
                    from pyflukaf import pyfluka_init_max_uid, pyfluka_set_synch_part
                except (ModuleNotFoundError, ImportError) as error:
                    self.stop()
                    self._warn(error)
                pyfluka_init_max_uid(max_particle_id)
                pyfluka_set_synch_part(E0, p0c, m0, A0, Z0, q0)
            self._max_particle_id = max_particle_id - 1 # FLUKA starts counting from 1, Python from 0
            self._tracking_initialised = True


    def view(self):
        if self.input_file is None:
            return
        self.interface.run_flair(self.input_file[0])


    # =================================
    # === Base methods to overwrite ===
    # =================================

    def _set_engine_properties(self, **kwargs):
        kwargs = super()._set_engine_properties(**kwargs)
        self._set_property('timeout_sec', kwargs)
        return kwargs


    def _reset_engine_settings(self):
        self.timeout_sec = None
        self.minimum_free_length_fortran_array = None
        self.relative_length_fortran_array = None


    def _generate_input_file(self, *, prototypes_file=None, include_files=[], **kwargs):
        from .fluka_input import create_fluka_input
        input_file, kwargs = create_fluka_input(element_dict=self._element_dict, cwd=self.cwd,
                                particle_ref=self.particle_ref, prototypes_file=prototypes_file,
                                include_files=include_files, verbose=self.verbose, **kwargs)
        self._set_seed_in_input_file(input_file)
        # The only thing left in kwargs are parameters to start the engine
        return input_file, kwargs


    def _pre_start(self, **kwargs):
        import xcoll as xc
        xc.fluka.interface.assert_gfortran_installed()
        xc.fluka.interface.set_fluka_environment()
        return kwargs


    def _start_engine(self, touches=False, fortran_debug_level=0, **kwargs):
        from .fluka_input import verify_insertion_file
        verify_insertion_file(self.input_file[1], self._element_dict)
        self._create_touches(touches)
        self._touches = bool(touches)
        if self.backend == 'fortran':
            self._init_fortran(fortran_debug_level)
        self._declare_network()
        self._start_server()


    def _stop_engine(self, **kwargs):
        self._rfluka_warning_given = False
        self._disconnect()
        # If the Popen process is still running, terminate it
        if self._server_process is not None:
            while self._server_process.poll() is None:
                sleep(1)
            self._server_process.terminate()
            self._server_process = None
        self.server_pid = None
        # Close the file pointer to the log
        if self._log_fid is not None:
            if not self._log_fid.closed:
                self._log_fid.close()
            self._log_fid = None
        self._log = None
        self._network_port = -1
        self._max_particle_id = -1
        self._flukaio_beta0 = None
        return kwargs


    def _is_running(self):
        # Is the Popen process still running?
        if self._server_process is None:
            self.stop()
            return False
        elif self._server_process.poll() is not None:
            self.stop()
            return False
        try:
            rprocs = self.interface.running_processes()
        except RuntimeError as e:
            self.stop()
            raise RuntimeError from e
        processes = [proc for proc in rprocs
                     if 'rfluka' in proc and 'defunct' not in proc]
        if len(processes) == 0:
            # Could not find a running rfluka
            self.stop()
            return False
        elif len(processes) == 1 and str(self.server_pid) in processes[0]:
            return True
        elif np.any([str(self.server_pid) in proc for proc in processes]):
            if not self._rfluka_warning_given:
                self._print("Warning: Found other instances of rfluka besides the current one!")
                self._rfluka_warning_given = True
            return True
        else:
            self._print("Warning: Found other instances of rfluka but not the current one!")
            self.stop()
            return False


    def _match_input_file(self):
        # Read the elements in the input file and compare to the elements in the engine,
        # overwriting parameters where necessary
        from .fluka_input import get_collimators_from_input_file
        input_dict = get_collimators_from_input_file(self.input_file[0])
        for name in input_dict:
            if name not in self._element_dict:
                self.stop()
                raise ValueError(f"Element {name} in input file not found in engine!")
        for name, ee in self._element_dict.items():
            if name not in input_dict:
                self._print(f"Warning: FlukaCollimator {name} not in FLUKA input file! "
                          + f"Maybe it was fully open. Deactivated")
                self._deactivate_element(ee)
                continue
            self._assert_element(ee)
            ee.fluka_id = input_dict[name]['fluka_id']
            if ee.assembly.is_crystal:
                ee.length_front = (input_dict[name]['length'])/2
                ee.length_back = (input_dict[name]['length'] - 2*ee.length)/2
            else:
                ee.length_front = (input_dict[name]['length'] - ee.length)/2
                ee.length_back = (input_dict[name]['length'] - ee.length)/2

            jaw = input_dict[name]['jaw']
            if jaw is not None and not hasattr(jaw, '__iter__'):
                jaw = [jaw, -jaw]
            if jaw is None or (jaw[0] is None and jaw[1] is None):
                ee.jaw = None
            else:
                if ee.assembly.is_crystal:
                    if jaw[0] is None:
                        if ee.side != 'right':
                            self._print(f"Warning: {name} is right-sided in the input file, "
                                    + "but not in the line! Overwritten by the former.")
                            ee.side = 'right'
                    elif not np.isclose(ee.jaw, jaw[0], atol=1e-9):
                        self._print(f"Warning: Jaw of {name} differs from input file "
                                + f"({ee.jaw} vs {jaw[0]})! Overwritten.")
                        ee.jaw = jaw[0]
                    if jaw[1] is None:
                        if ee.side != 'left':
                            self._print(f"Warning: {name} is left-sided in the input file, "
                                    + "but not in the line! Overwritten by the former.")
                            ee.side = 'left'
                    elif not np.isclose(ee.jaw, jaw[1], atol=1e-9):
                        self._print(f"Warning: Jaw of {name} differs from input file "
                                + f"({ee.jaw} vs {jaw[1]})! Overwritten.")
                        ee.jaw = jaw[1]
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
            tilt = input_dict[name]['tilt']
            if not hasattr(tilt, '__iter__'):
                tilt = [tilt, -tilt]
            if ee.assembly.is_crystal:
                if ee.side != 'right' and not np.isclose(ee.tilt, tilt[0], atol=1e-9):
                    self._print(f"Warning: Tilt_L of {name} differs from input file "
                            + f"({ee.tilt} vs {tilt[0]})! Overwritten.")
                    ee.tilt = tilt[0]
                if ee.side != 'left' and not np.isclose(ee.tilt, tilt[1], atol=1e-9):
                    self._print(f"Warning: Tilt_R of {name} differs from input file "
                            + f"({ee.tilt} vs {tilt[1]})! Overwritten.")
                    ee.tilt = tilt[1]
            else:
                if ee.side != 'right' and not np.isclose(ee.tilt_L, tilt[0], atol=1e-9):
                    self._print(f"Warning: Tilt_L of {name} differs from input file "
                            + f"({ee.tilt_L} vs {tilt[0]})! Overwritten.")
                    ee.tilt_L = tilt[0]
                if ee.side != 'left' and not np.isclose(ee.tilt_R, tilt[1], atol=1e-9):
                    self._print(f"Warning: Tilt_R of {name} differs from input file "
                            + f"({ee.tilt_R} vs {tilt[1]})! Overwritten.")
                    ee.tilt_R = tilt[1]


    def _get_input_files_to_clean(self, input_file, cwd, **kwargs):
        if cwd is not None:
            files_to_delete = ['prototypes.lbp', 'assignmat.inp', 'linebuilder.log',
                               'new_collgaps.dat', 'temp_fedb']
            files_to_delete = [cwd / f for f in files_to_delete]
            files_to_delete += list(cwd.glob(f'include_*.inp'))
            if input_file is not None:
                if not hasattr(input_file, '__iter__') or isinstance(input_file, str):
                    input_file = [input_file]
                files_to_delete += list(cwd.glob(f'{input_file[0].stem}*'))
                files_to_delete += self._all_input_files(input_file)
            return files_to_delete
        else:
            return []

    def _get_output_files_to_clean(self, input_file, cwd, **kwargs):
        if cwd is not None:
            files_to_delete = [network_file, fluka_log, pyfluka_log, server_log,
                               'fluka_isotope.log', 'fort.208', 'fort.251']
            files_to_delete = [cwd / f for f in files_to_delete]
            if input_file is not None:
                if not hasattr(input_file, '__iter__') or isinstance(input_file, str):
                    input_file = [input_file]
                files_to_delete += list(cwd.glob(f'ran{input_file[0].stem}*'))
                files_to_delete += list(cwd.glob(f'{input_file[0].stem}*'))
            # Remove fluka output files in case not auto-deleted
            files_to_delete += [
                    p for p in FsPath(cwd).glob("fluka_*")
                    if p.name.removeprefix("fluka_").isdigit()
            ]

            # Do not delete the extra files generated with the input file (they are deleted with clean_input_files)
            _input_files = self._get_input_files_to_clean(input_file, cwd, clean_all=False)
            files_to_delete  = [file for file in files_to_delete
                                if FsPath(file).resolve() not in _input_files]

            if input_file is not None:
                # Do not delete the input file itself
                files_to_delete  = [file for file in files_to_delete
                                    if FsPath(file).resolve() != input_file[0].resolve()]
            if input_file is not None:
                files_to_delete += self._all_input_files(input_file)
            return files_to_delete
        else:
            return []


    def _all_input_files(self, input_file):
        if not hasattr(input_file, '__iter__') or isinstance(input_file, str):
            input_file = [input_file]
        input_file = list(input_file)  # Make a copy to avoid modifying the original list
        for ff in ['insertion.txt','relcol.dat']:
            if ff not in [fff.name for fff in input_file]:
                input_file.append(input_file[0].parent / ff)
        return input_file


    # =======================
    # === Private Methods ===
    # =======================

    def _init_fortran(self, fortran_debug_level=0):
        if self.cwd is None:
            raise RuntimeError("FLUKA engine needs a working directory to init Fortran!")
        try:
            from pyflukaf import pyfluka_init
            pyfluka_init(debug_level=fortran_debug_level,
                         cwd_path=self.cwd.as_posix())
        except (ModuleNotFoundError, ImportError) as error:
            self.stop()
            self._warn(error)


    def _declare_network(self):
        self._network_nfo = self.cwd / network_file
        cmd = run(["hostname"], cwd=self.cwd, stdout=PIPE, stderr=PIPE)
        if cmd.returncode == 0:
            host = cmd.stdout.decode('UTF-8').strip().split('\n')[0]
        else:
            stderr = cmd.stderr.decode('UTF-8').strip().split('\n')
            raise RuntimeError(f"Could not declare hostname! Error given is:\n{stderr}")
        # Check if the hostname has a valid IP address
        try:
            host = socket.gethostbyname(host)
            try:
                socket.inet_aton(host)
            except socket.error:
                self._print(f"Warning: Hostname {host} is not a valid IP address. Setting it to localhost.")
                host = "localhost"
        except socket.gaierror:
            host = "localhost"
        with self._network_nfo.open('w') as fid:
            fid.write(f"{host}\n")


    def _start_server(self):
        import xcoll as xc
        log = self.cwd / server_log
        self._log = log
        self._log_fid = self._log.open('w')
        cmds = [xc.fluka.interface.fluka.as_posix(),
                self.input_file[0].as_posix(), '-e',
                xc.fluka.interface.flukaserver.as_posix(), '-M', "1"]
        self._print(f"Running `{' '.join(cmds)}` in folder {self._cwd}...")
        self._server_process = Popen(cmds, cwd=self.cwd, stdout=self._log_fid, stderr=self._log_fid)
        self.server_pid = self._server_process.pid
        sleep(1)
        if not self.is_running():
            raise RuntimeError(f"Could not start fluka server! See logfile {log}.")
        i = 0
        while True:
            sleep(2)
            i += 2
            if i%30 == 0:
                self._print("Network port not yet established (or missing executable "
                          + "permission on flukaserver). Waiting 30s.")
            with self._network_nfo.open('r') as fid:
                lines = fid.readlines()
                if len(lines) > 1:
                    self._network_port = int(lines[1].strip())
                    break
                if self._server_process.poll() is not None:
                    raise RuntimeError("The flukaserver died. Please check the FLUKA output.")
        self._print(f"Started fluka server on network port {self.network_port}. "
                  + f"Connecting (timeout: {self.timeout_sec})...   ", end='')
        if self.backend == 'python':
            from .flukaio import FlukaIOConnection, FlukaIOError
            with self._network_nfo.open('r') as fid:
                host = fid.readline().strip()
            try:
                self._flukaio = FlukaIOConnection(host, self.network_port,
                                    timeout=self.timeout_sec,
                                    is_alive=self._server_process_alive)
            except FlukaIOError:
                # The server is still waiting for a client: do not let stop() wait for it
                self._server_process.terminate()
                self.stop()
                raise
            self._flukaio_connected = True
        else:
            try:
                from pyflukaf import pyfluka_connect
                pyfluka_connect(self.timeout_sec)
                self._flukaio_connected = True
            except (ModuleNotFoundError, ImportError) as error:
                self.stop()
                self._warn(error)
        self._print(f"Done.")


    def _server_process_alive(self):
        return self._server_process is not None and self._server_process.poll() is None


    def _disconnect(self):
        if self._flukaio_connected:
            self._flukaio_connected = False
            self._print(f"Closing fluka server connection...   ", end='')
            if self._flukaio is not None:
                if not self._flukaio.close() and self._server_process is not None:
                    # No clean end of computation: the server would hang waiting for us
                    self._server_process.terminate()
                self._flukaio = None
            else:
                try:
                    from pyflukaf import pyfluka_close
                    pyfluka_close()  # TODO: is this what causes segfaults on crash?
                except (ModuleNotFoundError, ImportError) as error:
                    pass
            self._print(f"Done.")


    def _set_seed_in_input_file(self, input_file):
        input_file = FsPath(input_file[0])
        with input_file.open('r') as fid:
            lines = fid.readlines()
        for i, line in enumerate(lines):
            if 'RANDOMIZ' in line:
                lines[i] = f"RANDOMIZe        1.0{format_fluka_float(self.seed)}\n"
                break
        with input_file.open('w') as fid:
            fid.writelines(lines)


    def _create_touches(self, touches=None):
        # Create touches file (relcol.dat)
        if touches is True:
            touches = list(self._element_dict.keys())

        if touches is None or touches is False:
            return

        elif not hasattr(touches, '__iter__') or isinstance(touches, str):
            raise NotImplementedError("Only True/False or a list of collimator names "
                                    + "is allowed for `touches` for now.")
        else:
            relcol = (self.cwd / 'relcol.dat').resolve()
            # First line is the number of collimators, second line is the IDs (no newline at end)
            with relcol.open('w') as fid:
                fid.write(f'{len(touches)}\n')
                for touch in touches:
                    if touch not in self._element_dict:
                        raise ValueError(f"Collimator {touch} not in collimator dict, "
                                        + "but asked to write FLUKA touches!")
                    else:
                        fid.write(f'{self._element_dict[touch].fluka_id} ')
            self._input_file.append(relcol)
