# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import errno
import json
import select
import time
import os
import subprocess
import sys
from threading import Event, Thread

import pytest

from xcoll.xaux import filelock
from xcoll.xaux.filelock import FileLock


pytestmark = pytest.mark.xaux


def _child_lock(path, timeout=1):
    script = ("import sys, runpy; FileLock = runpy.run_path(sys.argv[1])['FileLock']; "
              "lock = FileLock(sys.argv[2], timeout=float(sys.argv[3])); "
              "lock.__enter__(); print('locked', flush=True); sys.stdin.read(); lock.__exit__()")
    return subprocess.Popen([sys.executable, '-c', script, filelock.__file__, str(path), str(timeout)],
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


@pytest.mark.parametrize('n_updates', [4, 20, 100])
def test_concurrent_updates(tmp_path, n_updates):
    # Exercise genuine independent processes, but do not import all of Xsuite
    # in each child or start 100 interpreters at once on a constrained runner.
    script = """
import json
import runpy
import sys
import time
from pathlib import Path

FileLock = runpy.run_path(sys.argv[1])['FileLock']
path = Path(sys.argv[2])
lock = FileLock(str(path) + '.lock', timeout=60)
print('ready', flush=True)
assert sys.stdin.readline().strip() == 'start'
for _ in range(int(sys.argv[3])):
    with lock:
        count = json.loads(path.read_text())
        time.sleep(0.002)  # Increase contention, not a synchronisation mechanism.
        path.write_text(json.dumps(count + 1))
"""
    path = tmp_path / 'count.json'
    path.write_text('0')
    n_workers = min(n_updates, 20)
    workers = []
    try:
        for ii in range(n_workers):
            count = n_updates // n_workers + (ii < n_updates % n_workers)
            workers.append(subprocess.Popen(
                [sys.executable, '-c', script, filelock.__file__, str(path), str(count)],
                stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                stderr=subprocess.PIPE, text=True))
        # Release the workers only when all have reached the start barrier.
        deadline = time.monotonic() + 120
        for worker in workers:
            ready, _, _ = select.select([worker.stdout], [], [],
                                         max(0, deadline - time.monotonic()))
            assert ready and worker.stdout.readline().strip() == 'ready'
        for worker in workers:
            worker.stdin.write('start\n')
            worker.stdin.flush()
        for worker in workers:
            _, stderr = worker.communicate(timeout=120)
            assert worker.returncode == 0, stderr
    finally:
        for worker in workers:
            if worker.poll() is None:
                worker.kill()
            worker.communicate(timeout=120)
    assert json.loads(path.read_text()) == n_updates


def test_lock_polling_jitter(tmp_path, monkeypatch):
    import fcntl
    flock = fcntl.flock
    attempts = []
    waits = []
    delays = iter([0.03, 0.07])

    def contend(fd, flags):
        if flags & fcntl.LOCK_NB and len(attempts) < 2:
            attempts.append(flags)
            raise BlockingIOError(errno.EAGAIN, 'Lock busy')
        return flock(fd, flags)

    def jitter(low, high):
        assert (low, high) == (0.025, 0.075)
        return next(delays)

    with monkeypatch.context() as mp:
        mp.setattr(fcntl, 'flock', contend)
        mp.setattr(filelock._poll_random, 'uniform', jitter)
        mp.setattr(filelock.time, 'sleep', waits.append)
        with FileLock(tmp_path / 'lock', timeout=10):
            pass
    assert waits == [0.03, 0.07]


@pytest.mark.parametrize('change', ['modify', 'create', 'delete'])
def test_lock_integrity_detects_external_change(tmp_path, change):
    path = tmp_path / 'data'
    if change != 'create':
        path.write_text('original')
    lock = FileLock(tmp_path / 'lock', protected_file=path)
    with lock:
        lock.check_integrity()
        if change == 'delete':
            path.unlink()
        else:
            path.write_text('external')
        with pytest.raises(RuntimeError, match='Protected file changed'):
            lock.check_integrity()
        # A reentrant acquisition must not reset the original snapshot.
        with lock:
            with pytest.raises(RuntimeError, match='Protected file changed'):
                lock.check_integrity()
    # A new outer acquisition takes a fresh snapshot.
    with lock:
        lock.check_integrity()
    with pytest.raises(RuntimeError, match='must be held'):
        lock.check_integrity()


def test_lock_integrity_is_optional(tmp_path):
    with FileLock(tmp_path / 'lock') as lock:
        with pytest.raises(RuntimeError, match='No protected_file'):
            lock.check_integrity()


def test_lock_file_cannot_be_protected_file(tmp_path):
    with pytest.raises(ValueError, match='distinct from the lock file'):
        FileLock(tmp_path / 'lock', protected_file=tmp_path / 'lock')


def test_failed_integrity_snapshot_releases_lock(tmp_path):
    path = tmp_path / 'data'
    path.mkdir()
    lock = FileLock(tmp_path / 'lock', protected_file=path)
    with pytest.raises(IsADirectoryError):
        with lock:
            pytest.fail('A directory was accepted as a protected file')
    path.rmdir()
    with lock:
        lock.check_integrity()
