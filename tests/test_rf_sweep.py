# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2024.                 #
# ######################################### #

import pytest
import numpy as np
import scipy.constants as sc
from pathlib import Path

import xobjects as xo
import xtrack as xt
import xcoll as xc
from xobjects.test_helpers import for_all_test_contexts


path = Path(__file__).parent / 'data'


@pytest.mark.xcother
@for_all_test_contexts(excluding=('ContextCupy', 'ContextPyopencl'))
@pytest.mark.parametrize("sweep, beam", [[-300, 1], [300, 2], [3500, 3]],
                         ids=["DP pos LHC", "DP neg LHC", "DP neg SPS"])
def test_rf_sweep(sweep, beam, test_context):
    num_turns = 6000
    num_particles = 5
    if beam == 3:
        bh = 3.5e-3
        sweep *= 25
        line = xt.load(path / f'sequence_sps_q20_inj.json.gz')['sps']
        line.insert('cavity_mid', xt.Marker(), at=2822) # Inside thick cavity as to slice it
        tt_c = line.get_table().rows['ac.*']
        assert 'ThickSliceCavity' in tt_c.element_type
    else:
        bh = 3.e-4
        env = xt.load(path / f'sequence_lhc_run3_b{beam}.json.gz')
        line = env[f'lhcb{beam}']

    line.build_tracker(_context=test_context)

    part = line.build_particles(
                            delta=np.linspace(-0.7*bh, 0.7*bh, num_particles),
                            x_norm=0,
                            px_norm=0,
                            y_norm=0,
                            py_norm=0,
                            _context=test_context
                        )

    rf_sweep = xc.RFSweep(line)
    rf_sweep.prepare(sweep_per_turn=sweep/num_turns)
    rf_sweep.info()
    line.track(particles=part, num_turns=num_turns)

    # This sweep is 3.5 buckets, so check that all particles are at least 3 buckets away
    # negative sweep => positive off-momentum etc
    if not isinstance(test_context, xo.ContextCpu):
        part.move(_context=xo.ContextCpu())
    if sweep < 0:
        assert np.all(part.delta > 3*bh)
    else:
        assert np.all(part.delta < -3*bh)


@pytest.mark.xcother
@for_all_test_contexts(excluding=('ContextCupy', 'ContextPyopencl'))
def test_rf_sweep_harmonic_number(test_context):
    """Test that RFSweep correctly resolves frequency from harmonic when frequency==0."""
    num_turns = 6000
    num_particles = 5
    env = xt.load(path / f'sequence_lhc_run3_b2.json.gz')
    line = env['lhcb2']

    # Find the main RF cavity and record its frequency, then switch to harmonic number
    tt_c = line.get_table().rows[[nn for nn, ttt in zip(
        line.get_table().name, line.get_table().element_type)
        if 'Cavity' in ttt and 'CrabCavity' not in ttt]]
    cav_name = tt_c.name[0]
    original_freq = env[cav_name].frequency
    beta0 = line.particle_ref.beta0[0]
    L = line.get_length()
    harmonic = int(np.round(original_freq * L / beta0 / sc.c))

    # Set harmonic number instead of frequency
    env[cav_name].frequency = 0
    env[cav_name].harmonic = harmonic

    assert np.isclose(env[cav_name].frequency, 0)
    assert env[cav_name].harmonic == harmonic

    line.build_tracker(_context=test_context)

    part = line.build_particles(delta=np.linspace(-2e-4, 2e-4, num_particles),
                                x_norm=0, px_norm=0, y_norm=0, py_norm=0,
                                _context=test_context)

    sweep = -300
    rf_sweep = xc.RFSweep(line)
    rf_sweep.prepare(sweep_per_turn=sweep/num_turns)

    # After prepare, frequency should have been resolved and harmonic zeroed
    assert np.isclose(env[cav_name].harmonic, 0)
    assert np.isclose(env[cav_name].frequency, original_freq, rtol=1e-6)

    rf_sweep.info()
    line.track(particles=part, num_turns=num_turns)

    # Same result as the standard LHC b2 negative sweep test
    if not isinstance(test_context, xo.ContextCpu):
        part.move(_context=xo.ContextCpu())
    assert np.all(part.delta > 1.5e-3)


@pytest.mark.gpu
@pytest.mark.xcother
@for_all_test_contexts(excluding=('ContextCpu',))
def test_rf_sweep_GPU_context(test_context):
    """Smoke-test device tracking without a pathological 6000-turn workload."""

    # A small stable ring is sufficient to exercise device-side installation,
    # expressions, and tracking. Compiling the 102k-element LHC line would
    # dominate this smoke test without adding GPU-context coverage.
    num_cells = 6
    cell_angle = float(2*np.pi/num_cells)
    env = xt.Environment()
    env.new('qf', xt.Multipole, length=0.2, knl=[0, 0.2])
    env.new('drift', xt.Drift, length=1)
    env.new('qd', xt.Multipole, length=0.2, knl=[0, -0.2])
    env.new('bend', xt.Multipole, length=1, knl=[cell_angle],
            hxl=cell_angle)
    env.new('cavity', xt.Cavity, frequency=10e6, voltage=6e6,
            phase=float(np.pi))
    line = env.new_line(components=num_cells * [
        'qf', 'drift', 'qd', 'drift', 'bend', 'drift'
    ] + ['cavity'])
    line.particle_ref = xt.Particles('proton', p0c=7e12)
    line.build_tracker(_context=test_context)
    part = line.build_particles(delta=np.linspace(-2e-4, 2e-4, 5),
                                x_norm=0, px_norm=0, y_norm=0, py_norm=0,
                                _context=test_context)

    rf_sweep = xc.RFSweep(line)
    rf_sweep.prepare(sweep_per_turn=-0.05)
    initial_sweep = rf_sweep.current_sweep_value
    line.track(particles=part, num_turns=2)

    assert rf_sweep.current_sweep_value < initial_sweep
    part.move(_context=xo.ContextCpu())
    assert np.all(np.isfinite(part.delta))


@pytest.mark.xcother
def test_rf_sweep_old_style():
    num_turns = 6000
    num_particles = 5
    env = xt.load(path / f'sequence_lhc_run3_b2.json.gz')
    line = env['lhcb2']

    line.build_tracker()

    part = line.build_particles(delta=np.linspace(-2e-4, 2e-4, num_particles),
                                x_norm=0, px_norm=0, y_norm=0, py_norm=0)

    sweep = -300
    rf_sweep = xc.RFSweep(line)
    with pytest.warns(FutureWarning, match="The `sweep` argument is deprecated."):
        with pytest.warns(FutureWarning, match="The `num_turns` argument is deprecated."):
            rf_sweep.info(sweep=sweep, num_turns=num_turns)
    with pytest.warns(FutureWarning):
        rf_sweep.track(sweep=sweep, num_turns=num_turns, particles=part)

    # This sweep is 3.5 buckets, so check that all particles are at least 3 buckets away
    # negative sweep => positive off-momentum etc
    part.move(_context=xo.ContextCpu())
    assert np.all(part.delta > 1.5e-3)
