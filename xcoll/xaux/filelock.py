# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import errno
import hashlib
import math
import os
import time
from random import SystemRandom
from threading import RLock, get_ident


# Do not perturb the caller's random sequence or share it across forks.
_poll_random = SystemRandom()


class FileLock:
    """Exclusive Unix file lock, reentrant on the same instance and thread.

    All writers must use the same lock file, on a filesystem supporting
    interprocess advisory locks. Never unlink the lock file: another process
    may already have it open. Do not fork while a lock is held.

    If protected_file (distinct from the lock file) is provided, snapshot its
    content (or absence) on the outermost acquisition. Call check_integrity() just before publishing a
    replacement to detect changes by non-cooperating writers. This is a
    best-effort check, not a substitute for shared locking. A deliberate write
    is not checked on context exit.
    """

    def __init__(self, path, timeout=60, *, protected_file=None):
        self.path = os.fspath(path)
        self.timeout = float(timeout)
        if not math.isfinite(self.timeout) or self.timeout < 0:
            raise ValueError("FileLock timeout must be finite and non-negative.")
        self._mutex = RLock()
        self._depth = 0
        self._fd = None
        self._pid = os.getpid()
        self._owner = None
        self._protected_file = (None if protected_file is None
                                else os.path.abspath(protected_file))
        if self._protected_file == os.path.abspath(self.path):
            raise ValueError("The protected file must be distinct from the lock file.")
        self._initial_hash = None

    def _file_hash(self):
        try:
            with open(self._protected_file, 'rb') as fid:
                return hashlib.file_digest(fid, 'sha256').digest()
        except FileNotFoundError:
            return None

    def check_integrity(self):
        """Check the original file immediately before replacing it."""
        if self._protected_file is None:
            raise RuntimeError("No protected_file was specified for this Xcoll lock.")
        if self._pid != os.getpid() or self._owner != get_ident():
            raise RuntimeError(f"Xcoll lock must be held to check integrity: {self.path}")
        if self._file_hash() != self._initial_hash:
            raise RuntimeError(f"Protected file changed while holding Xcoll lock: {self._protected_file}")

    def __enter__(self):
        import fcntl
        if self._pid != os.getpid():
            # A fork must not treat a lock held by the parent as reentrant.
            if self._fd is not None:
                raise RuntimeError(f"Cannot reuse an inherited active lock: {self.path}")
            self._mutex = RLock()
            self._depth = 0
            self._pid = os.getpid()
        deadline = time.monotonic() + self.timeout
        if not self._mutex.acquire(timeout=self.timeout):
            raise TimeoutError(f"Timed out acquiring Xcoll lock {self.path}")
        fd = None
        try:
            if self._depth == 0:
                # A writable descriptor is needed for exclusive locks over NFS.
                fd = os.open(self.path, os.O_CREAT | os.O_RDWR | os.O_NOFOLLOW, 0o666)
                while True:
                    try:
                        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
                        break
                    except OSError as err:
                        if err.errno not in (errno.EACCES, errno.EAGAIN,
                                            errno.EWOULDBLOCK, errno.EINTR):
                            # Never fall back to a host-local or unlocked operation.
                            raise
                        remaining = deadline - time.monotonic()
                        if remaining <= 0:
                            raise TimeoutError(f"Timed out acquiring Xcoll lock {self.path}") from err
                        # Jitter avoids synchronised retries by many workers.
                        time.sleep(min(_poll_random.uniform(0.025, 0.075), remaining))
                if self._protected_file is not None:
                    self._initial_hash = self._file_hash()
                self._fd = fd
                self._owner = get_ident()
            self._depth += 1
            return self
        except BaseException:
            try:
                if fd is not None:
                    os.close(fd)
            finally:
                self._mutex.release()
            raise

    def __exit__(self, *exc):
        import fcntl
        if self._pid != os.getpid():
            # Inherited descriptors must never unlock the parent's lock.
            raise RuntimeError(f"Cannot release an inherited lock: {self.path}")
        if self._owner != get_ident():
            raise RuntimeError(f"Xcoll lock must be held to release it: {self.path}")
        self._depth -= 1
        try:
            if self._depth == 0:
                fd, self._fd = self._fd, None
                self._owner = None
                self._initial_hash = None
                try:
                    fcntl.flock(fd, fcntl.LOCK_UN)
                finally:
                    os.close(fd)
        finally:
            self._mutex.release()
