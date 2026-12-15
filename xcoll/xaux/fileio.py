# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import os
import json
from contextlib import contextmanager
from tempfile import TemporaryDirectory

from . import FsPath


@contextmanager
def _atomic_output(path, before_replace=None):
    # Stage on the destination filesystem, so publication is a single rename.
    # On error (including a failed integrity check), keep the old file intact.
    path = FsPath(path)
    with TemporaryDirectory(dir=path.parent) as tmp:
        replacement = FsPath(tmp) / path.name
        yield replacement
        if before_replace is not None:
            before_replace()
        os.replace(replacement, path)


def _atomic_json_dump(data, path, *, before_replace=None, **kwargs):
    """Serialise to a temporary file, then atomically replace the destination."""
    with _atomic_output(path, before_replace) as replacement:
        with replacement.open('w') as fid:
            json.dump(data, fid, **kwargs)


def _atomic_copy(source, path, *, before_replace=None):
    """Copy a file, then atomically replace the destination."""
    with _atomic_output(path, before_replace) as replacement:
        FsPath(source).copy_to(replacement, method='mount')
