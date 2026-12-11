# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2025.                 #
# ######################################### #

import numpy as np

import xtrack as xt
from xtrack.particles.particles import LAST_INVALID_STATE

from .engine_server import pack_arrays, unpack_arrays, PARTICLE_FIELDS_IN, PARTICLE_FIELDS_INOUT
from ...constants import (LOST_ON_MATERIAL, LOST_ON_MATERIAL_SEC,
                          LOST_WITHOUT_SPEC, EXCITED_ION_STATE,
                          HIT_ON_GEANT4_SEC, SECONDARY_PARTICLE)

# State that the BDSIM link (TrackXSuite) gives to primaries that did not
# survive the element. Mapped to the Xcoll loss states in track_core.
_BDSIM_LOST_STATE = -333

def track_pre(coll, particles):
    import xcoll as xc

    if not xc.bdsim.engine.assert_ready_to_track_or_skip(
    coll, particles, _necessary_attributes=['geant4_id']):
        return False  # Stop tracking

    # Correct for 250nm BDSIM margin
    # TODO: need to understand this margin better. What is BDSIM doing?
    # Does this work with tilts?
    coll._drift(particles, -coll.length_front)

    return True  # Continue tracking


def track_post(coll, particles):
    coll._drift(particles, -coll.length_back)

    # Ensure no leftover states
    assert np.sum(particles.state==LOST_WITHOUT_SPEC) == 0
    alive_states = np.unique(particles.state[particles.state > 0])
    alive_states = alive_states[(alive_states > SECONDARY_PARTICLE) & (alive_states <= 399)]
    if any(alive_states):
        raise ValueError(f"After tracking through Geant4, some particles still "
                         f"have temporary hit states: {alive_states}. This "
                         f"should not happen.")



def _print_element(coll, num_part, link_id=None):
    mat = getattr(coll, 'material', None)
    if mat is not None:
        mat = getattr(mat, 'name', None) or getattr(mat, 'geant4_name', None) or mat
    if hasattr(coll, 'bdsim_type'):        # generic BdsimElement
        el_type = f"{coll.__class__.__name__} ({coll.bdsim_type})"
    else:
        el_type = coll.__class__.__name__
    jaw = getattr(coll, 'jaw', None)
    if jaw is None:
        jaw_str = '-'
    elif hasattr(jaw, '__iter__'):
        jaw_str = '[' + ', '.join('None' if jj is None else f"{jj*1e3:.4f}" for jj in jaw) + '] mm'
    else:
        jaw_str = f"{jaw*1e3:.4f} mm"
    print(f"Xcoll:      tracking {num_part:7d} particles through {coll.name} "
          f"({coll.geant4_id}, link ID {link_id}):  material {mat},  type {el_type},  "
          f"length {coll.length:.4g} m,  jaw {jaw_str}", flush=True)


def track_core(coll, part):
    import xcoll as xc

    if part.lost_particles_are_hidden:
        raise RuntimeError("BDSIM tracking needs access to the full particle "
                           "arrays; unhide lost particles first.")

    # Snapshot before BDSIM touches the arrays
    state_in = part.state.copy()
    delta_in = part.delta.copy()
    sent     = state_in > 0                       # TrackXSuite sends all active particles
    free_in  = state_in == LAST_INVALID_STATE     # slots available for secondaries
    was_sec  = np.isin(state_in, [SECONDARY_PARTICLE, HIT_ON_GEANT4_SEC])

    engine    = xc.bdsim.engine
    verbosity = engine.verbosity
    bdsim_id  = engine._link_ids[coll.geant4_id]
    if verbosity > 0:
        _print_element(coll, int(sent.sum()), bdsim_id)
    if engine.reentry_protection_enabled:
        # BDSIM runs in another process: send the arrays, and copy the result back
        blob = pack_arrays(part, PARTICLE_FIELDS_IN)
        result = unpack_arrays(engine._link.track(bdsim_id, coll.geant4_id, blob, verbosity))
        for ff in PARTICLE_FIELDS_INOUT:
            # Write into the memory directly, as the link does in-process: assigning
            # through xtrack's linked arrays (e.g. delta) skips inactive slots, which
            # are the ones the new particles are in (their state is not updated yet)
            np.asarray(getattr(part, ff))[:] = result[ff]
    else:
        # With verbosity > 0, the link prints its own view of the element (from BDSIM/Geant4)
        engine._link.link.TrackXSuite(bdsim_id, coll.geant4_id, part, verbosity)

    # ---- Primaries --------------------------------------------------------
    lost = sent & (part.state == _BDSIM_LOST_STATE)
    part.state[lost & ~was_sec] = LOST_ON_MATERIAL
    part.state[lost &  was_sec] = LOST_ON_MATERIAL_SEC

    survived = sent & (part.state == 1)
    # BDSIM returns surviving primaries with state 1: restore the secondary flag
    part.state[survived & was_sec] = SECONDARY_PARTICLE
    if coll.mark_scattered_particles:
        # delta is recomputed from the BDSIM momentum, so allow for round-off
        scattered = survived & ~np.isclose(part.delta, delta_in, rtol=0, atol=1e-12)
        part.state[scattered] = SECONDARY_PARTICLE

    # ---- Secondaries ------------------------------------------------------
    # TrackXSuite only fills the physics coordinates of new particles; all other
    # per-particle fields in those slots are still LAST_INVALID_STATE.
    idx_new = np.flatnonzero(free_in & (part.state != LAST_INVALID_STATE))
    if len(idx_new) > 0:
        # Map parent_particle_id -> slot index of the parent (among the sent particles)
        idx_sent = np.flatnonzero(sent)
        order    = np.argsort(part.particle_id[idx_sent])
        ids_sorted = part.particle_id[idx_sent][order]
        parents  = part.parent_particle_id[idx_new]
        pos      = np.searchsorted(ids_sorted, parents)
        pos[pos >= len(ids_sorted)] = 0
        if not np.all(ids_sorted[pos] == parents):
            missing = np.unique(parents[ids_sorted[pos] != parents])
            raise RuntimeError(f"BDSIM returned secondaries with unknown parent IDs: {missing}")
        idx_parents = idx_sent[order][pos]

        # Copy the reference and bookkeeping fields from the parent. Write to the
        # underlying arrays, as p0c/gamma0/beta0 are linked variables.
        part._p0c[idx_new]    = part._p0c[idx_parents]
        part._gamma0[idx_new] = part._gamma0[idx_parents]
        part._beta0[idx_new]  = part._beta0[idx_parents]
        part.weight[idx_new]  = part.weight[idx_parents]
        part.ax[idx_new]      = part.ax[idx_parents]
        part.ay[idx_new]      = part.ay[idx_parents]
        part.spin_x[idx_new]  = 0.
        part.spin_y[idx_new]  = 0.
        part.spin_z[idx_new]  = 0.
        part.anomalous_magnetic_moment[idx_new] = 0.

        # Fresh, unique particle IDs
        max_id = part.particle_id[~free_in].max()
        part.particle_id[idx_new] = np.arange(max_id + 1, max_id + 1 + len(idx_new))

        # States
        new_state = np.ones(len(idx_new), dtype=np.int64)
        if coll.mark_scattered_particles:
            new_state[:] = SECONDARY_PARTICLE
        else:
            new_state[was_sec[idx_parents]] = SECONDARY_PARTICLE
        # Excited ion states are not supported (and would fail when resent to BDSIM)
        pdg_new = part.pdg_id[idx_new]
        new_state[(pdg_new > 999999999) & ((pdg_new % 10) != 0)] = EXCITED_ION_STATE
        part.state[idx_new] = new_state

        # Independent random number streams for the new particles
        if part._has_valid_rng_state():
            tmp = xt.Particles(_context=part._buffer.context, x=np.zeros(len(idx_new)))
            tmp._init_random_number_generator(
                seeds=np.random.randint(1, 2**31 - 1, size=len(idx_new)))
            for nn in ['_rng_s1', '_rng_s2', '_rng_s3', '_rng_s4']:
                getattr(part, nn)[idx_new] = getattr(tmp, nn)

    if verbosity > 1:
        print(f"    survived: {int(survived.sum())},  lost: {int(lost.sum())},  "
              f"secondaries: {len(idx_new)}", flush=True)

    # Update the derived energy variables (pzeta, rpp, rvv) of all active
    # particles, from the delta written by BDSIM
    part.update_delta(part.delta.copy())

    part.reorganize()
