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
                          VIRTUAL_ENERGY, VIRTUAL_ENERGY_SEC,
                          HIT_ON_GEANT4_SEC, SECONDARY_PARTICLE)

# State that the BDSIM link (TrackXSuite) gives to primaries that did not
# survive the element. Mapped to the Xcoll loss states in track_core.
_BDSIM_LOST_STATE = -333

def track_pre(coll, particles):
    import xcoll as xc

    if not xc.bdsim.engine.assert_ready_to_track_or_skip(
    coll, particles, _necessary_attributes=['geant4_id']):
        return False  # Stop tracking

    # Correct for the 250 nm BDSIM margin: BDSIM adds a safety margin of
    # 2.5*BDSSamplerCustom::ChordLength() = 250 nm to the element (collMargin in
    # TrackXSuite). Particles are drifted by -length_front here and by -length_back in
    # track_post (length_front = -length_back = 250 nm), treating the margin as a drift.
    # TODO: understand the margin better (why 2.5 chord lengths, and where exactly BDSIM
    #     adds it, i.e. how it is split over both ends). Verified for untilted elements
    #     (test_install_and_track_routes, to ~1e-18 m), but not yet with jaw tilts
    #     (jawTiltLeft/Right) or tilted crystals, where the jaw/crystal surface at the
    #     element ends is not perpendicular to s.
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
    state_in  = part.state.copy()
    delta_in  = np.asarray(part._delta).copy()
    chi_in    = np.asarray(part.chi).copy()
    qratio_in = np.asarray(part.charge_ratio).copy()
    energy_in = np.asarray(part.energy).copy()
    sent      = state_in > 0                      # TrackXSuite sends all active particles
    free_in   = state_in == LAST_INVALID_STATE    # slots available for secondaries
    was_sec   = np.isin(state_in, [SECONDARY_PARTICLE, HIT_ON_GEANT4_SEC])
    if not np.any(sent):
        return
    # Tolerance on energy differences (as in the Geant4 engine)
    precision = float(part.p0c[np.flatnonzero(sent)[0]]) * 1.e-12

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

    # The link only writes delta: the derived energy variables (ptau, pzeta, rpp, rvv)
    # are updated below. Until the end, lost particles get temporary positive states
    # (-LOST_ON_MATERIAL etc.), such that xtrack keeps updating their energy.

    # ---- Primaries --------------------------------------------------------
    lost     = sent & (part.state == _BDSIM_LOST_STATE)
    survived = sent & (part.state == 1)
    # The link gives lost primaries an effective delta (incoming energy minus that of
    # all secondaries); the energy is instead accounted for below, after filtering the
    # secondaries, so start again from the incoming energy.
    part._delta[lost] = delta_in[lost]
    part.state[lost & ~was_sec] = -LOST_ON_MATERIAL
    part.state[lost &  was_sec] = -LOST_ON_MATERIAL_SEC
    part.state[survived & was_sec] = SECONDARY_PARTICLE   # BDSIM returns state 1

    # ---- Secondaries ------------------------------------------------------
    # TrackXSuite only fills the physics coordinates of new particles; all other
    # per-particle fields in those slots are still LAST_INVALID_STATE.
    idx_new = np.flatnonzero(free_in & (part.state != LAST_INVALID_STATE))
    if len(idx_new) > 0:
        # Only keep the requested particle types; the energy of the others is
        # deposited (it is not subtracted from their parent below)
        q_new = part.charge_ratio[idx_new] * part.q0
        keep = engine._physics_settings.mask_particle_return_types(part.pdg_id[idx_new], q_new)
        # Neutral and massless particles can't be represented (yet): xtrack needs a
        # charge, and the link gives them chi = 0 or a non-finite delta.
        keep &= (np.abs(q_new) > 1.e-12) & np.isfinite(part.chi[idx_new]) \
              & np.isfinite(part._delta[idx_new]) & (part.chi[idx_new] != 0)
        idx_drop = idx_new[~keep]
        idx_new  = idx_new[keep]
        for ff in PARTICLE_FIELDS_INOUT:   # back to free slots
            np.asarray(getattr(part, ff))[idx_drop] = LAST_INVALID_STATE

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
        new_state[(pdg_new > 999999999) & ((pdg_new % 10) != 0)] = -EXCITED_ION_STATE
        part.state[idx_new] = new_state

        # Independent random number streams for the new particles
        if part._has_valid_rng_state():
            tmp = xt.Particles(_context=part._buffer.context, x=np.zeros(len(idx_new)))
            tmp._init_random_number_generator(
                seeds=np.random.randint(1, 2**31 - 1, size=len(idx_new)))
            for nn in ['_rng_s1', '_rng_s2', '_rng_s3', '_rng_s4']:
                getattr(part, nn)[idx_new] = getattr(tmp, nn)
    else:
        idx_parents = np.zeros(0, dtype=np.int64)

    # ---- Energy -----------------------------------------------------------
    # Update the derived energy variables of all particles touched by BDSIM
    touched = sent.copy()
    touched[idx_new] = True
    part._update_energy_deviations(delta=np.asarray(part._delta).copy(), mask=touched)

    # Energy lost by the surviving particles (ionisation, and given to secondaries)
    E_diff = np.zeros(len(part.state))
    E_diff[survived] = energy_in[survived] - np.asarray(part.energy)[survived]
    if np.any(E_diff < -precision):
        raise ValueError("BDSIM returned a particle with an energy higher than the incoming one!")
    # All particles above have their delta from BDSIM. For a particle that did not lose
    # energy, that delta differs from the incoming one only by round-off (from the
    # conversion to a momentum and back, with Geant4's reference momentum): put back
    # the incoming delta exactly, so that such particles are not changed at all.
    # The mass and charge are restored as well, as BDSIM can return a slightly different
    # mass (e.g. the PDG mass for a secondary that was created with Geant4's dynamic
    # mass): delta is normalised to the mass, so the incoming delta is only consistent
    # with the incoming mass (otherwise the energy changes by E*dm/m).
    no_loss = survived & (E_diff < precision)
    E_diff[no_loss] = 0.
    if np.any(no_loss):
        np.asarray(part.chi)[no_loss] = chi_in[no_loss]
        np.asarray(part.charge_ratio)[no_loss] = qratio_in[no_loss]
        part._update_energy_deviations(delta=delta_in.copy(), mask=no_loss)
    surv_prim = survived & ~was_sec
    surv_sec  = survived &  was_sec
    coll._acc_ionisation_loss     += np.sum(E_diff[surv_prim] * part.weight[surv_prim])
    coll._acc_ionisation_loss_sec += np.sum(E_diff[surv_sec] * part.weight[surv_sec])

    # Energy carried away by the returned secondaries
    E_children = np.bincount(idx_parents, weights=np.asarray(part.energy)[idx_new],
                             minlength=len(part.state))
    # A surviving parent already lost this energy above: it is not ionisation loss
    parent_survived = survived & (E_children > 0)
    if np.any(parent_survived):
        if np.any(E_diff[parent_survived] - E_children[parent_survived] < -precision):
            raise ValueError("BDSIM returned secondaries with a surviving parent, but with more "
                             "energy than the parent lost!")
        surv_prim = parent_survived & ~was_sec
        surv_sec  = parent_survived &  was_sec
        coll._acc_ionisation_loss     -= np.sum(E_children[surv_prim] * part.weight[surv_prim])
        coll._acc_ionisation_loss_sec -= np.sum(E_children[surv_sec] * part.weight[surv_sec])
        E_children[parent_survived] = 0.
    # A lost parent keeps the energy it deposited. If that is lower than its rest mass, it
    # can't be represented by the original particle: make it a virtual particle with a
    # fake mass (E = 2m) to avoid negative square roots.
    mask_virtual = lost & (E_children > 0) \
                 & (np.asarray(part.energy) - E_children < np.asarray(part.mass))
    if np.any(mask_virtual):
        beta0 = np.asarray(part._beta0)[mask_virtual]
        virtual_mass = (np.asarray(part.energy) - E_children)[mask_virtual] / np.sqrt(2)
        old_mass = np.asarray(part.mass)[mask_virtual]
        new_ptau = np.asarray(part.ptau).copy()
        old_ptau = new_ptau[mask_virtual]
        part.chi[mask_virtual] = part.mass0 / virtual_mass * part.charge_ratio[mask_virtual]
        new_ptau[mask_virtual] = (1/beta0 + old_ptau) * old_mass / virtual_mass - 1/beta0
        part._update_energy_deviations(ptau=new_ptau, mask=mask_virtual)
        part.state[mask_virtual & ~was_sec] = -VIRTUAL_ENERGY
        part.state[mask_virtual &  was_sec] = -VIRTUAL_ENERGY_SEC
    # Now subtract the children's energy from the lost parents
    part.add_to_energy(-E_children)

    # ---- Final states -----------------------------------------------------
    for temp_state in [LOST_ON_MATERIAL, LOST_ON_MATERIAL_SEC, VIRTUAL_ENERGY,
                       VIRTUAL_ENERGY_SEC, EXCITED_ION_STATE]:
        part.state[part.state == -temp_state] = temp_state
    if coll.mark_scattered_particles:
        part.state[survived & (E_diff > 0)] = SECONDARY_PARTICLE

    if verbosity > 1:
        print(f"    survived: {int(survived.sum())},  lost: {int(lost.sum())},  "
              f"virtual: {int(mask_virtual.sum())},  secondaries: {len(idx_new)}", flush=True)

    part.reorganize()
