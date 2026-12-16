# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

"""Compatibility alias for the constants implementation in xcoll.xaux."""
import sys
from .xaux import xoconstants as _implementation

sys.modules[__name__] = _implementation
