# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

# FLUKA aborts on particle ids above MPPBUN (mgdraw.f); Xcoll must stop before sending them.
# These tests need neither FLUKA nor a compiler.

import numpy as np
import pytest

import xcoll as xc
from xcoll.scattering_routines.fluka.engine import FLUKA_MAX_PARTICLE_ID
from xcoll.scattering_routines.fluka.track import check_fluka_particle_ids


def test_limit_value():
    # PARAMETER (MPPBUN = 100000) in fluka_coupling/fluka/mgdraw.f
    assert FLUKA_MAX_PARTICLE_ID == 100_000


def test_ids_sent_to_fluka():
    # Xcoll ids start from 0, FLUKA ids from 1: Xcoll id 99999 is FLUKA id 100000, the last allowed
    check_fluka_particle_ids(np.arange(90_000), 'tcp.d6l7.b1')
    check_fluka_particle_ids(np.array([5, 99_999]), 'tcp.d6l7.b1')
    # A secondary numbered above the primaries crossing the limit, as in the failing ASD jobs
    with pytest.raises(RuntimeError, match=r'FLUKA id 100,001 would be sent to tcspm.e5r7.b1'):
        check_fluka_particle_ids(np.array([35_199, 99_993, 100_000]), 'tcspm.e5r7.b1')


def test_init_tracking_too_many_primaries():
    # Checked before anything is sent to FLUKA, so no FLUKA server is needed
    engine = xc.fluka.engine
    assert not engine._tracking_initialised
    with pytest.raises(ValueError, match='above the FLUKA limit of 100,000'):
        engine.init_tracking(FLUKA_MAX_PARTICLE_ID + 1)
    assert not engine._tracking_initialised
