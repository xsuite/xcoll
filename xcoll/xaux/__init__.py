# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

try:
    from xaux import FsPath, ranID, count_required_arguments
except (ImportError, ModuleNotFoundError):
    from .fspath import FsPath
    from .other import ranID, count_required_arguments
from .constructor import (
    track_construction,
    skip_if_being_constructed,
    super_if_being_constructed
)
from .context import temporary_cwd
from .filelock import FileLock
