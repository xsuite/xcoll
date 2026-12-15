# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import pytest
from functools import cache

try:
    import rpyc
except ImportError as e:
    rpyc = None
import xcoll as xc

@cache
def is_old_bdsim():
    # No unstable particles returned in older BDSIM
    interface = xc.geant4.interface
    if not interface.ready:
        return True
    return interface.bdsim_older_than(compare_version="1.7.7.develop")

engine_params = [
    pytest.param("fluka", marks=pytest.mark.fluka),
    pytest.param("geant4", marks=pytest.mark.geant4),
    pytest.param("bdsim", marks=pytest.mark.bdsim)
]

all_engine_params = [
    pytest.param("everest", marks=pytest.mark.everest),
    pytest.param("fluka", marks=pytest.mark.fluka),
    pytest.param("geant4", marks=pytest.mark.geant4),
    pytest.param("bdsim", marks=pytest.mark.bdsim)
]

def check_skip(engine):
    if engine == "fluka":
        if not xc.fluka.interface.ready:
            pytest.skip("FLUKA installation not found")
    elif engine == "geant4":
        if not xc.geant4.interface.ready:
            pytest.skip("BDSIM+Geant4 installation not found")
        if rpyc is None:
            pytest.skip("rpyc not installed")
    elif engine == "bdsim":
        if not xc.bdsim.interface.ready or not xc.bdsim.interface.compiled:
            pytest.skip("BDSIM installation (with Python bindings) not found")

@cache
def check_skip_old_bdsim(engine, check_old_bdsim=True):
    if engine == "geant4" and check_old_bdsim and is_old_bdsim():
        pytest.skip("Old BDSIM version detected; "
                    "skipping tests needing new version")

