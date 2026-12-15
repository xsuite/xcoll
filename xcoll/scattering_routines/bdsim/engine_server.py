# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2025                  #
# ######################################### #

# This module is imported both by Xcoll and, stand-alone, by the rpyc server
# process that runs BDSIM (re-entry protection). It must therefore only depend
# on numpy (and on bdsim, imported lazily).

import io
import json
from types import SimpleNamespace

import numpy as np


# The particle arrays used by the BDSIM link (TrackXSuite). mass_ratio is only
# read (it is a derived property in xtrack), the others are read and written.
PARTICLE_FIELDS_INOUT = ['x', 'y', 'px', 'py', 'zeta', 'delta', 'chi', 'charge_ratio', 's',
                         'pdg_id', 'particle_id', 'parent_particle_id', 'state',
                         'at_element', 'at_turn']
PARTICLE_FIELDS_IN = PARTICLE_FIELDS_INOUT + ['mass_ratio']


def pack_arrays(source, fields):
    buf = io.BytesIO()
    np.savez(buf, **{ff: np.asarray(getattr(source, ff)) for ff in fields})
    return buf.getvalue()


def unpack_arrays(blob):
    with np.load(io.BytesIO(blob)) as loaded:
        # Copy, such that the arrays are writable and contiguous
        return {kk: np.array(loaded[kk]) for kk in loaded.files}


class ElementSpec:
    """Description of a `bdsim.Element`, as plain Python data.

    It records the element type, name, and `set_value` calls, such that the
    element can be built in another process (the rpyc server) as well.
    """

    def __init__(self, element_type, name):
        if not isinstance(element_type, str):
            element_type = element_type.name   # a bdsim ElementType enum
        self.type = element_type.upper()
        self.name = str(name)
        self.values = []

    def set_value(self, key, value):
        if isinstance(value, (bool, np.bool_)):
            value = bool(value)
        elif isinstance(value, (int, np.integer)):
            value = int(value)
        elif isinstance(value, (float, np.floating)):
            value = float(value)
        elif not isinstance(value, str):
            raise ValueError(f"Unsupported type {type(value).__name__} for BDSIM "
                           + f"parameter {key}!")
        self.values.append((str(key), value))

    def to_json(self):
        return json.dumps({'type': self.type, 'name': self.name, 'values': self.values})

    @classmethod
    def from_json(cls, string):
        data = json.loads(string)
        self = cls(data['type'], data['name'])
        for key, value in data['values']:
            self.set_value(key, value)
        return self

    def build(self):
        import bdsim
        g4el = bdsim.Element()
        g4el.type = getattr(bdsim.elementtype.ElementType, self.type)
        g4el.name = self.name
        for key, value in self.values:
            g4el.set_value(key, value)
        return g4el

    def __repr__(self):
        return f"ElementSpec({self.type}, {self.name}, {self.values})"


class BDSIMServer:
    """The BDSIM link, living in the rpyc server process.

    Only plain data (str, int, float, bytes) is passed over the connection.
    """

    def __init__(self):
        self.link = None
        self.bdsim = None

    def start(self, input_file, reference_pdg, reference_ekin, relative_energy_cut,
              reference_ion_charge, seed, batch_mode=True):
        import bdsim
        self.link = bdsim.BDSLinkTrackerInterface.GetInstance(
                            input_file,
                            referenceParticlePDG=int(reference_pdg),
                            referenceKineticEnergy=float(reference_ekin),
                            relativeEnergyCut=float(relative_energy_cut),
                            referenceIonCharge=int(reference_ion_charge),
                            seed=int(seed),
                            batchMode=bool(batch_mode))
        self.bdsim = self.link.GetBDSIMLink()

    def add_element(self, spec_json):
        return int(self.bdsim.AddLinkElement(ElementSpec.from_json(spec_json).build()))

    def track(self, link_id, name, blob, verbosity=0):
        part = SimpleNamespace(**unpack_arrays(blob))
        self.link.TrackXSuite(int(link_id), str(name), part, int(verbosity))
        return pack_arrays(part, PARTICLE_FIELDS_INOUT)
