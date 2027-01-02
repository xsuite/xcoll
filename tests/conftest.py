# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import os
import pytest
import shutil
from pathlib import Path
from _common_api import check_skip

import xcoll as xc


pytest_plugins = ("pytest_memory",)


@pytest.fixture(scope="session")
def running_with_xdist(worker_id):
    return worker_id != "master"

def pytest_runtest_setup(item):
    # If any engine marker applies to this test item, run the skip check.
    if item.get_closest_marker("fluka") is not None:
        check_skip("fluka")

    if item.get_closest_marker("geant4") is not None:
        check_skip("geant4")


@pytest.hookimpl(tryfirst=True)
def pytest_collection_modifyitems(config, items):
    # Check the collected items (including inherited and parameter marks),
    # rather than just the decorators on the test functions. This must also
    # run without xdist and before marker-based deselection.
    xcoll_markers = {'black', 'everest', 'fluka', 'geant4', 'longtest',
                     'xcother', 'xaux', 'context_dependent', 'serial', 'gpu'}
    unmarked = [item.nodeid for item in items
                if not any(item.get_closest_marker(mark) is not None
                           for mark in xcoll_markers)]
    if unmarked:
        raise pytest.UsageError(
            "Tests without an Xcoll marker:\n  " + "\n  ".join(unmarked))

    # Only change ordering and collection when running under xdist
    running_xdist = hasattr(config, "workerinput") or config.getoption("-n") not in (None, 0, 1)
    if not running_xdist:
        return

    for item in items:
        if item.get_closest_marker("serial"):
            item.add_marker(pytest.mark.skip("Serial test cannot run under xdist"))

    # Stable sort: long tests first, everything else keeps its original order
    items.sort(
        key=lambda item: item.get_closest_marker("longtest") is None
    )


@pytest.fixture(autouse=True)
def reset_engines():
    for wrapper in (xc.fluka, xc.geant4):
        if wrapper._engine is not None:
            wrapper._engine.reset(clean=True)
    yield
    for wrapper in (xc.fluka, xc.geant4):
        if wrapper._engine is not None:
            wrapper._engine.reset(clean=True)


@pytest.fixture
def register_cleanup():
    paths = []

    def add(path):
        paths.append(path)

    yield add

    for p in paths:
        if Path(p).is_dir():
            shutil.rmtree(p, ignore_errors=True)
        elif Path(p).is_file():
            try:
                Path(p).unlink()
            except Exception:
                pass


def pytest_addoption(parser):
    parser.addoption('--afs-test-dir', default=os.environ.get('XCOLL_TEST_AFS_DIR'),
                     help='Writable AFS scratch parent for filesystem integration tests.')
    parser.addoption('--eos-test-dir', default=os.environ.get('XCOLL_TEST_EOS_DIR'),
                     help='Writable EOS scratch parent for filesystem integration tests.')
