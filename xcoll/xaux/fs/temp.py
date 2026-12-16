# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

"""Lazily allocate a process-local temporary directory."""
import atexit
import os
import shutil
import tempfile
from threading import Lock


class _LazyTempDir:
    def __init__(self):
        self._directory = None
        self._lock = Lock()
        self._pid = os.getpid()
        atexit.register(self.cleanup)
        if hasattr(os, 'register_at_fork'):
            os.register_at_fork(after_in_child=self._after_fork)

    def _after_fork(self):
        self._directory = None
        self._lock = Lock()
        self._pid = os.getpid()

    @property
    def name(self):
        with self._lock:
            if self._directory is None:
                self._directory = tempfile.mkdtemp()
            return self._directory

    def cleanup(self):
        with self._lock:
            if self._pid == os.getpid() and self._directory is not None:
                shutil.rmtree(self._directory, ignore_errors=True)
                self._directory = None


_tempdir = _LazyTempDir()
