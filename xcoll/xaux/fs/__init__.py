# copyright ############################### #
# This file is part of the Xaux Package.    #
# Copyright (c) CERN, 2024.                 #
# ######################################### #

from .fs import FsPath, LocalPath, LocalPosixPath, LocalWindowsPath
from .afs import AfsPath, AfsPosixPath, AfsWindowsPath
from .eos import EosPath, EosPosixPath, EosWindowsPath
from .eos_methods import is_egroup_member
from .fs_methods import make_stat_result, size_expand
from .io import cp, mv

_xrdcp_use_ipv4 = True

# For testing
_skip_afs_software = False
_skip_eos_software = False
_force_xrdcp = False
_force_eoscmd = False


__all__ = ['FsPath', 'LocalPath', 'LocalPosixPath', 'LocalWindowsPath',
           'AfsPath', 'AfsPosixPath', 'AfsWindowsPath', 'afs_accessible',
           'EosPath', 'EosPosixPath', 'EosWindowsPath', 'eos_accessible',
           'is_egroup_member', 'make_stat_result', 'size_expand', 'cp', 'mv']


def __getattr__(name):
    # Keep the boolean API without probing either filesystem at import time.
    if name == 'afs_accessible':
        from . import afs
        return afs.afs_accessible
    if name == 'eos_accessible':
        from . import eos_methods
        return eos_methods.eos_accessible
    raise AttributeError(name)
