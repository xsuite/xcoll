# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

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

    if item.get_closest_marker("bdsim") is not None:
        check_skip("bdsim")


def pytest_collection_modifyitems(config, items):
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
    for wrapper in (xc.fluka, xc.geant4, xc.bdsim):
        if wrapper._engine is not None:
            wrapper._engine.reset(clean=True)
    yield
    for wrapper in (xc.fluka, xc.geant4, xc.bdsim):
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
