# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import errno
import os
import subprocess
import sys
from threading import Event, Thread

import pytest

from xcoll.xaux.filelock import FileLock


def _child_lock(path, timeout=1):
    script = ("import sys; from xcoll.xaux.filelock import FileLock; "
              "lock = FileLock(sys.argv[1], timeout=float(sys.argv[2])); "
              "lock.__enter__(); print('locked', flush=True); sys.stdin.read(); lock.__exit__()")
    return subprocess.Popen([sys.executable, '-c', script, str(path), str(timeout)],
                            stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True)


def test_reentrant_and_interprocess_lock(tmp_path):
    path = tmp_path / 'lock'
    lock = FileLock(path, timeout=0.1)
    with lock:
        inode = path.stat().st_ino
        with lock:
            with pytest.raises(TimeoutError, match='Xcoll lock'):
                with FileLock(path, timeout=0):
                    pytest.fail('A separate lock acquired an already held file')
        worker = _child_lock(path, timeout=0)
        try:
            _, stderr = worker.communicate(timeout=120)
            assert worker.returncode != 0
            assert 'TimeoutError' in stderr
        finally:
            if worker.poll() is None:
                worker.kill()
                worker.wait()
    with FileLock(path, timeout=0):
        assert path.stat().st_ino == inode
    assert path.exists()


def test_lock_released_after_exception(tmp_path):
    path = tmp_path / 'lock'
    lock = FileLock(path, timeout=0)
    with pytest.raises(ValueError):
        with lock:
            raise ValueError('failure')
    with lock:
        pass


def test_lock_released_after_process_exit(tmp_path):
    path = tmp_path / 'lock'
    worker = _child_lock(path)
    try:
        # The child holds the lock until stdin is closed or it is killed.
        # Poll without depending on process startup speed.
        import select
        ready, _, _ = select.select([worker.stdout], [], [], 120)
        assert ready and worker.stdout.readline().strip() == 'locked'
        with pytest.raises(TimeoutError):
            with FileLock(path, timeout=0):
                pytest.fail('Child still holds the lock')
    finally:
        worker.kill()
        worker.communicate(timeout=120)
    with FileLock(path, timeout=2):
        assert path.exists()


def test_lock_does_not_hide_filesystem_error(tmp_path, monkeypatch):
    import fcntl
    path = tmp_path / 'lock'
    lock = FileLock(path, timeout=0)
    def fail(*args):
        raise OSError(errno.ENOLCK, 'No locks available')
    with monkeypatch.context() as mp:
        mp.setattr(fcntl, 'flock', fail)
        with pytest.raises(OSError) as exc:
            with lock:
                pytest.fail('Lock failure was ignored')
        assert exc.value.errno == errno.ENOLCK
    with lock:
        pass


def test_lock_serialises_threads(tmp_path):
    lock = FileLock(tmp_path / 'lock', timeout=0.1)
    finished = Event()
    errors = []
    def attempt():
        try:
            with lock:
                errors.append("Acquired another thread's lock")
        except TimeoutError:
            pass
        except BaseException as err:
            errors.append(err)
        finally:
            finished.set()
    with lock:
        worker = Thread(target=attempt)
        worker.start()
        assert finished.wait(30)
    worker.join(timeout=30)
    assert not errors
