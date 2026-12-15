# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2025.                 #
# ######################################### #

from .general import _pkg_root, __version__, citation

from .beam_elements import (BlackAbsorber, BlackCrystal, TransparentCollimator, TransparentCrystal,
                            EverestBlock, EverestCollimator, EverestCrystal, Geant4Collimator,
                            Geant4CollimatorTip, Geant4Crystal, FlukaCollimator, FlukaCrystal,
                            BlowUp, EmittanceMonitor, BeamGasMarker,
                            collimator_classes, crystal_classes, element_classes,
                            BdsimElement, BdsimCollimator, BdsimCrystal)
from .materials import Material, RefMaterial
from .scattering_routines.fluka import FlukaPrototype, FlukaAssembly, create_generic_assembly
from .scattering_routines.geant4 import Geant4Engine
from .scattering_routines.bdsim import BdsimEngine
from .colldb import CollimatorDatabase
from .interaction_record import InteractionRecord
from .rf_sweep import RFSweep, prepare_rf_sweep
from .lossmap import LossMap, MultiLossMap
from .particles_tree import ParticlesTree
from .beamgas import BeamGasGenerator, BeamGasResult
from .line_tools import XcollLineAPI
from .environment_tools import XcollEnvironmentAPI

from .constants import particle_states, particle_state_names, interactions, interaction_names

# Initialise the Xcoll environment
from .package_env import BaseInterface as _BaseInterface
interface = _BaseInterface()

# Initialise FLUKA environment
from .scattering_routines.fluka.wrapper import FlukaWrapper as _FlukaWrapper
fluka = _FlukaWrapper()

# Initialise Geant4 environment
from .scattering_routines.geant4.wrapper import Geant4Wrapper as _Geant4Wrapper
geant4 = _Geant4Wrapper()

# Initialise BDSIM environment
from .scattering_routines.bdsim.wrapper import BdsimWrapper as _BdsimWrapper
bdsim = _BdsimWrapper()

# print("If you use Xcoll in your simulations, please cite us :-)")
# print(citation)
