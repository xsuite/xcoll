# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2025.                 #
# ######################################### #

import io

import xtrack as xt

from .reference_masses import fluka_masses_meta
from .reference_names import fluka_names_meta
from .prototype import FlukaPrototypeAccessor, FlukaAssemblyAccessor
from .engine import FlukaEngine
from .environment import FlukaInterface
from ..wrapper import BaseWrapper
from ...xaux import FsPath


class FlukaWrapper(BaseWrapper):
    """Wrapper for all FLUKA functions."""

    _engine_cls = FlukaEngine
    _interface_cls = FlukaInterface
    _particle_masses_meta = fluka_masses_meta
    _particle_names_meta = fluka_names_meta

    @property
    def lib_dir(self):
        return self._interface_cls._lib_dir

    @property
    def flukaio_lib(self):
        """Installed linker archive, without initialising the FLUKA interface."""
        path = self.lib_dir / 'libflukaio.a'
        return path if path.is_file() else None

    def _lazy_load_engine(self):
        self.interface._assert_fedb_metadata_current()
        super()._lazy_load_engine()

    @property
    def assemblies(self):
        self.interface._assert_fedb_metadata_current()
        return FlukaAssemblyAccessor()

    @property
    def prototypes(self):
        self.interface._assert_fedb_metadata_current()
        return FlukaPrototypeAccessor()

    @property
    def card_alignment(self):
        return "* ..+....1....+....2....+....3....+....4....+....5....+....6....+....7.."

    def view(self, elements=None, *, input_file=None):
        if elements:
            if input_file:
                raise ValueError("Cannot view elements and input file at the same time!")
            part = xt.Particles.reference_from_pdg_id(pdg_id='proton', p0c=1e9)
            input_file = self.engine.generate_input_file(elements=elements, particle_ref=part)
        elif input_file is None:
            raise ValueError("Either elements or input_file must be provided!")
        if not hasattr(input_file, '__iter__') or isinstance(input_file, (str, io.IOBase)):
            input_file = [input_file]
        self.interface.run_flair(input_file[0])
        if elements:
            # Input file was generated from elements, so we can remove it
            for f in input_file:
                if FsPath(f).exists():
                    FsPath(f).unlink()
