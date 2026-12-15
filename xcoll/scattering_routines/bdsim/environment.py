# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2025.                 #
# ######################################### #

import os
import requests
from subprocess import run

from ...package_env import BaseInterface
from ...general import _pkg_root
try:
    from xaux import FsPath  # TODO: once xaux is in Xsuite keep only this
except (ImportError, ModuleNotFoundError):
    from ...xaux import FsPath


# Minimum BDSLinkTrackerInterface.XcollLinkAPIVersion this version of xcoll works with
REQUIRED_LINK_API_VERSION = 1


class BdsimInterface(BaseInterface):
    _read_only_paths = {'bdsim': 0, 'geant4': 0}

    def __init__(self):
        super().__init__()
        self._in_constructor = True
        self._geant4 = None
        self._bdsim = None
        self._in_constructor = False
        self._geant4_sourced = False
        self._bdsim_sourced = False
        try:
            cmd = run(['which', 'geant4-config'], capture_output=True)
        except FileNotFoundError:
            pass
        else:
            if cmd.returncode == 0:
                path = FsPath(cmd.stdout.decode().strip())
                if path.exists():
                    self._geant4 = path
                    self._geant4_sourced = True
        try:
            cmd = run(['which', 'bdsim'], capture_output=True)
        except FileNotFoundError:
            pass
        else:
            if cmd.returncode == 0:
                path = FsPath(cmd.stdout.decode().strip())
                if path.exists():
                    self._bdsim = path
                    self._bdsim_sourced = True

    @property
    def compiled(self):
        if self.geant4 is None or self.bdsim is None:
            return False
        try:
            import bdsim
            return hasattr(bdsim, 'BDSLinkTrackerInterface')
        except (ModuleNotFoundError, ImportError) as error:
            return False

    @property
    def ready(self):
        return super().ready and self._geant4_sourced and self._bdsim_sourced

    def compile(self, verbose=True, verbose_compile_output=False):
        # Check all dependencies
        # not needed
        pass

    def assert_geant4_installed(self):
        if self.geant4 is None:
            raise RuntimeError("Could not find Geant4 installation! Please install Geant4.")
        if not self._geant4_sourced:
            raise RuntimeError(f"Geant4 installation found in {self.geant4} "
                               f"but not active! Please source environment.")

    def assert_bdsim_installed(self):
        if self.bdsim is None:
            raise RuntimeError("Could not find BDSIM installation! Please install BDSIM.")
        if not self._bdsim_sourced:
            raise RuntimeError(f"BDSIM installation found in {self.bdsim} "
                               f"but not active! Please source environment.")

    def assert_environment_ready(self):
        self.assert_geant4_installed()
        self.assert_bdsim_installed()
        super().assert_environment_ready()


    def get_bdsim_version(self):
        cmd = run(['bdsim', '--version'], capture_output=True)
        if cmd.returncode != 0:
            stderr = cmd.stderr.decode('UTF-8').strip()
            raise RuntimeError(f"Failed to run 'bdsim --version'!\nError given is:\n{stderr}")
        return cmd.stdout.decode('UTF-8').strip()

    @property
    def link_api_version(self):
        """Version of the xcoll API of the BDSIM link (0 if the link predates it)."""
        import bdsim
        return int(getattr(bdsim.BDSLinkTrackerInterface, 'XcollLinkAPIVersion', 0))

    def assert_link_api_version(self):
        # The BDSIM version alone is not enough: develop builds all carry the same version
        found = self.link_api_version
        if found < REQUIRED_LINK_API_VERSION:
            try:
                bdsim_version = self.get_bdsim_version()
            except RuntimeError:
                bdsim_version = 'unknown'
            raise RuntimeError(f"The BDSIM link is too old for this version of xcoll: found "
                    f"link API version {found} (BDSIM {bdsim_version}), but at least version "
                    f"{REQUIRED_LINK_API_VERSION} is needed. Please update BDSIM to a version "
                    f"that includes the xcoll link changes (the xcoll-link-upstream branch, "
                    f"until it is released), and rebuild it.")
