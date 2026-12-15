# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import errno
import math
import os
import time
from threading import RLock


class FileLock:
    """Exclusive Unix file lock, reentrant on the same instance and thread.

    All writers must use the same lock file, on a filesystem supporting
    interprocess advisory locks. Never unlink the lock file: another process
    may already have it open. Do not fork while a lock is held.
    """

    def __init__(self, path, timeout=60):
        self.path = os.fspath(path)
        self.timeout = float(timeout)
        if not math.isfinite(self.timeout) or self.timeout < 0:
            raise ValueError("FileLock timeout must be finite and non-negative.")
        self._mutex = RLock()
        self._depth = 0
        self._fd = None
        self._pid = os.getpid()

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
                        time.sleep(min(0.05, remaining))
                self._fd = fd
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
        self._depth -= 1
        try:
            if self._depth == 0:
                fd, self._fd = self._fd, None
                try:
                    fcntl.flock(fd, fcntl.LOCK_UN)
                finally:
                    os.close(fd)
        finally:
            self._mutex.release()
