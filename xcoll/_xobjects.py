# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import xcoll as xc


# Declare paths and libraries to xobjects
def get_build_info():
    flukaio_lib = xc.fluka.flukaio_lib
    return {
        "include_dirs": [xc._pkg_root.parent],
        "libraries": ["flukaio"] if flukaio_lib is not None else [],
        "library_dirs": [flukaio_lib.parent] if flukaio_lib is not None else [],
    }
