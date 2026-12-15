# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import time
import pytest
import numpy as np
from pathlib import Path

import xtrack as xt
import xpart as xp
import xcoll as xc

try:
    import rpyc
except ImportError:
    rpyc = None


particle_ref = xt.Particles('proton', p0c=6.8e12)


@pytest.mark.serial
@pytest.mark.bdsim
def test_serial_bdsim():
    # Without re-entry protection, BDSIM runs in this process: this can only be
    # done once per process, so this test needs a fresh process (see run_bdsim.sh)
    if xc.bdsim.engine._already_started:
        pytest.skip("Cannot run serial BDSIM test - BdsimEngine has ran before.")

    num_part = 1000
    coll = xc.BdsimCollimator(length=0.6, jaw=0.001, material='Ti')
    xc.bdsim.engine.particle_ref = particle_ref
    xc.bdsim.engine.reentry_protection_enabled = False
    part = xp.build_particles(x=np.random.normal(coll.jaw_L + 1e-4, 1e-4, num_part),
                              particle_ref=particle_ref, _capacity=num_part*4)

    cwd = Path.cwd()
    xc.bdsim.engine.start(elements=coll, seed=1993)
    assert not xc.bdsim.engine.reentry_protection_enabled
    assert xc.bdsim.engine._server is None
    temp_cwd = xc.bdsim.engine._cwd
    assert cwd != temp_cwd
    assert temp_cwd.exists()
    assert Path.cwd() == cwd
    assert xc.bdsim.engine._already_started
    assert not (temp_cwd / 'rpyc.log').exists()
    assert xc.bdsim.engine.input_file.exists()

    part_init = part.copy()
    t_start = time.time()
    coll.track(part)
    print(f"Time per track: {(time.time()-t_start)*1e3:.2f}ms for "
        + f"{num_part} protons through {coll.length:.2f}m")
    assert (part.state == xc.headers.particle_states.LOST_WITHOUT_SPEC).sum() == 0
    assert (part.state == xc.headers.particle_states.LOST_ON_MATERIAL).sum() > 0
    assert (part.state == 1).sum() > 0
    assert (part.particle_id >= num_part).sum() > 0   # secondaries
    coll.track(part)   # second pass, including the secondaries

    xc.bdsim.engine.stop(clean=True)
    assert cwd == Path.cwd()
    assert not temp_cwd.exists()
    assert xc.bdsim.engine._cwd is None
    assert xc.bdsim.engine._link is None
    assert xc.bdsim.engine._already_started

    with pytest.raises(RuntimeError, match="Cannot restart BDSIM engine in non-reentry-safe mode"):
        xc.bdsim.engine.start(elements=coll, seed=1993)

    # The same in a separate BDSIM process (rpyc), where the particle arrays are sent
    # over a connection, must give exactly the same particles
    if rpyc is None:
        return
    xc.bdsim.engine.reentry_protection_enabled = True
    xc.bdsim.engine.start(elements=coll, seed=1993)
    assert xc.bdsim.engine._server is not None
    part_rpyc = part_init.copy()
    coll.track(part_rpyc)
    coll.track(part_rpyc)
    xc.bdsim.engine.stop(clean=True)
    for field in ['x', 'px', 'y', 'py', 'zeta', 'delta', 'ptau', 'rpp', 'rvv', 'chi',
                  'charge_ratio', 's', 'p0c', 'beta0', 'gamma0', 'weight', 'pdg_id',
                  'particle_id', 'parent_particle_id', 'state', 'at_element', 'at_turn']:
        assert np.array_equal(getattr(part, field), getattr(part_rpyc, field),
                              equal_nan=field not in ['pdg_id', 'particle_id',
                              'parent_particle_id', 'state', 'at_element', 'at_turn']), field
