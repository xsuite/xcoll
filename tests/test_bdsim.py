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

needs_rpyc = pytest.mark.skipif(rpyc is None, reason="rpyc not installed (needed to restart BDSIM)")


def _stop_if_running():
    if xc.bdsim.engine.is_running():
        xc.bdsim.engine.stop(clean=True)


# =========================================================================== #
# Engine                                                                      #
# =========================================================================== #

@pytest.mark.bdsim
@pytest.mark.parametrize('old_version', [None, 0], ids=['no_attribute', 'version_0'])
def test_link_api_version(monkeypatch, old_version):
    # A BDSIM build without the link changes xcoll relies on is refused at start,
    # before anything is started. The BDSIM version itself can't tell this for develop builds.
    import bdsim
    from xcoll.scattering_routines.bdsim.environment import REQUIRED_LINK_API_VERSION
    _stop_if_running()
    assert xc.bdsim.interface.link_api_version >= REQUIRED_LINK_API_VERSION

    if old_version is None:   # a link from before the API version existed
        monkeypatch.delattr(bdsim.BDSLinkTrackerInterface, 'XcollLinkAPIVersion')
    else:
        monkeypatch.setattr(bdsim.BDSLinkTrackerInterface, 'XcollLinkAPIVersion', old_version)
    assert xc.bdsim.interface.link_api_version == (old_version or 0)

    coll = xc.BdsimCollimator(length=0.6, jaw=0.001, material='Ti')
    xc.bdsim.engine.particle_ref = particle_ref
    with pytest.raises(RuntimeError, match='BDSIM link is too old'):
        xc.bdsim.engine.start(elements=coll, seed=1993)
    assert not xc.bdsim.engine.is_running()


@pytest.mark.bdsim
@needs_rpyc
def test_neutral_particles_warning():
    # The BDSIM link does not return neutral particles yet: warn when they are requested
    import warnings
    _stop_if_running()
    coll = xc.BdsimCollimator(length=0.6, jaw=0.001, material='Ti')
    xc.bdsim.engine.particle_ref = particle_ref
    try:
        xc.bdsim.engine.return_none = True
        xc.bdsim.engine.return_photons = True
        with pytest.warns(UserWarning, match='does not return neutral particles'):
            xc.bdsim.engine.start(elements=coll, seed=1993)
        xc.bdsim.engine.stop(clean=True)

        # Not with the default settings
        xc.bdsim.engine.reset_physics_settings()
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            xc.bdsim.engine.start(elements=coll, seed=1993)
        assert not any('neutral particles' in str(ww.message) for ww in caught)
    finally:
        xc.bdsim.engine.stop(clean=True)
        xc.bdsim.engine.reset_physics_settings()


@pytest.mark.bdsim
def test_interaction_record_warning():
    # Impacts etc. are not logged for BDSIM elements yet: warn when they are requested
    import warnings
    _stop_if_running()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        coll = xc.BdsimCollimator(length=0.6, jaw=0.001, material='Ti')
        crys = xc.BdsimCrystal(length=0.004, jaw=0.001, material='Si', bending_angle=50e-6)
    assert not any('Interaction records' in str(ww.message) for ww in caught)
    with pytest.warns(UserWarning, match='Interaction records'):
        xc.InteractionRecord(elements=[coll, crys], record_impacts=True)
    for attr in ['record_impacts', 'record_exits', 'record_scatterings']:
        el = xc.BdsimCollimator(length=0.6, jaw=0.001, material='Ti')
        with pytest.warns(UserWarning, match='Interaction records'):
            setattr(el, attr, True)


@pytest.mark.bdsim
@needs_rpyc
def test_reload_bdsim():
    # With re-entry protection (rpyc), every start runs BDSIM in a new process,
    # such that the engine can be restarted. The same seed gives the same result.
    num_part = 1000
    _stop_if_running()

    coll = xc.BdsimCollimator(length=0.6, jaw=0.001, material='Ti')
    xc.bdsim.engine.particle_ref = particle_ref
    part_init = xp.build_particles(x=np.random.normal(coll.jaw_L + 1e-4, 1.e-4, num_part),
                                   particle_ref=particle_ref, _capacity=num_part*4)
    part = []
    for seed in [1993, 1993, 1993, 2001]:
        part.append(part_init.copy())
        cwd = Path.cwd()
        xc.bdsim.engine.start(elements=coll, seed=seed)
        assert xc.bdsim.engine.reentry_protection_enabled
        assert xc.bdsim.engine.seed == seed
        temp_cwd = xc.bdsim.engine._cwd
        assert cwd != temp_cwd
        assert Path.cwd() == cwd
        assert xc.bdsim.engine._already_started
        assert xc.bdsim.engine._server is not None
        assert xc.bdsim.engine._server.poll() is None   # the BDSIM process is alive
        assert (temp_cwd / 'rpyc.log').exists()
        assert xc.bdsim.engine.input_file.exists()
        assert not Path('rpyc.log').exists()

        t_start = time.time()
        coll.track(part[-1])
        print(f"Time per track: {(time.time()-t_start)*1e3:.2f}ms for "
            + f"{num_part} protons through {coll.length:.2f}m")
        assert (part[-1].state == xc.headers.particle_states.LOST_WITHOUT_SPEC).sum() == 0
        assert (part[-1].state == xc.headers.particle_states.LOST_ON_MATERIAL).sum() > 0
        assert (part[-1].state == 1).sum() > 0

        server = xc.bdsim.engine._server
        xc.bdsim.engine.stop(clean=True)
        assert cwd == Path.cwd()
        assert not temp_cwd.exists()
        assert xc.bdsim.engine._cwd is None
        assert xc.bdsim.engine._link is None
        assert xc.bdsim.engine._server is None
        assert server.poll() is not None                  # the BDSIM process has ended
        assert xc.bdsim.engine._already_started
        assert not Path('rpyc.log').exists()

    # The same seed gives the same particles
    for i in range(1, 3):
        for field in ['x', 'px', 'y', 'py', 'zeta', 'delta']:
            assert np.allclose(getattr(part[0], field), getattr(part[i], field), atol=1e-12)
        for field in ['state', 'particle_id', 'parent_particle_id', 'pdg_id']:
            assert np.all(getattr(part[0], field) == getattr(part[i], field))
    # A different seed does not
    assert not np.array_equal(part[0].x, part[3].x)


@pytest.mark.bdsim
@needs_rpyc
def test_black_absorbers():
    # With all collimators infinite absorbers, BDSIM must give exactly the same
    # survivors as the Xcoll BlackAbsorber (checks the jaw positions and angles)
    n_part = 10_000
    jaws = np.array([0.03, -0.02])
    co = np.array([-0.01, 0.01])
    L = 0.873
    _stop_if_running()

    bd_collimators = []
    ba_collimators = []
    for angle in [0, 45, 90, 137.5]:
        shift = co[0]*np.cos(np.deg2rad(angle)) + co[1]*np.sin(np.deg2rad(angle))
        bd_collimators.append(xc.BdsimCollimator(length=L, angle=angle, jaw=jaws+shift,
                                                 material='Be'))
        ba_collimators.append(xc.BlackAbsorber(length=L, angle=angle, jaw=jaws+shift))

    xc.bdsim.engine.particle_ref = particle_ref
    xc.bdsim.engine.start(elements=bd_collimators, seed=1993, _all_black=True)

    x = np.random.uniform(-0.1, 0.1, n_part)
    y = np.random.uniform(-0.1, 0.1, n_part)
    px = np.random.uniform(-1e-3, 1e-3, n_part)
    py = np.random.uniform(-1e-3, 1e-3, n_part)
    part_init = xp.build_particles(x=x, y=y, px=px, py=py, particle_ref=particle_ref,
                                   _capacity=n_part*8)
    for bd_coll, ba_coll in zip(bd_collimators, ba_collimators):
        part = part_init.copy()
        part_ba = part_init.copy()
        bd_coll.track(part)
        ba_coll.track(part_ba)
        part.sort(interleave_lost_particles=True)
        part_ba.sort(interleave_lost_particles=True)

        assert np.all(part.state <= 1)
        assert np.all(part_ba.state <= 1)
        assert np.all(part.particle_id < n_part)           # nothing comes out of a black absorber
        mask = part.state == 1
        mask_ba = part_ba.state == 1
        assert 0 < mask.sum() < n_part
        assert mask.sum() == mask_ba.sum()
        assert np.all(part.particle_id[mask] == part_ba.particle_id[mask_ba])
        # Survivors are just drifted (BDSIM agrees to ~1 nm, the angles exactly)
        assert np.allclose(part.x[mask], part_ba.x[mask_ba], atol=5e-9, rtol=0)
        assert np.allclose(part.y[mask], part_ba.y[mask_ba], atol=5e-9, rtol=0)
        assert np.allclose(part.px[mask], part_ba.px[mask_ba], atol=1e-15, rtol=0)
        assert np.allclose(part.py[mask], part_ba.py[mask_ba], atol=1e-15, rtol=0)

    xc.bdsim.engine.stop(clean=True)


@pytest.mark.bdsim
@needs_rpyc
def test_no_energy_change_without_loss():
    # Regression test: a secondary created by Geant4 can have a mass that differs
    # from the PDG mass by numerical noise (~1e-10 relative). When such a particle
    # passes another element without losing energy, BDSIM returns the PDG mass, while
    # Xcoll restores the incoming delta. As delta is normalised to the particle mass,
    # the mass must be restored as well, otherwise the energy changes by E*dm/m.
    n_part = 1000
    _stop_if_running()
    coll = xc.BdsimCollimator(length=0.6, angle=0, jaw=0.001, material='MG6403Fc')
    xc.bdsim.engine.particle_ref = particle_ref
    xc.bdsim.engine.start(elements=coll, seed=4567, verbose=False)
    ref = xc.bdsim.engine.particle_ref

    # Protons that miss the jaws, with lower energies (as secondaries) and noisy masses
    mass_ratio = 1 + np.random.uniform(-2e-10, 2e-10, n_part)
    part_init = xt.Particles(x=np.random.uniform(-5e-4, 5e-4, n_part),
                             y=np.random.uniform(-5e-4, 5e-4, n_part),
                             delta=np.random.uniform(-0.85, 0, n_part),  # above the 10% energy cut
                             mass_ratio=mass_ratio, chi=1/mass_ratio,
                             pdg_id=2212, p0c=ref.p0c[0], mass0=ref.mass0,
                             q0=ref.q0, _capacity=2*n_part)
    part_init.state[n_part//2:n_part] = xc.constants.SECONDARY_PARTICLE
    part = part_init.copy()
    coll.track(part)
    xc.bdsim.engine.stop(clean=True)

    part.sort(interleave_lost_particles=True)
    mask = slice(0, n_part)
    assert np.array_equal(part.particle_id[mask], part_init.particle_id[mask])
    assert np.array_equal(part.state[mask], part_init.state[mask])
    assert np.all(part.state[n_part:] < -99999)    # no secondaries
    # Nothing may change: the mass exactly, the energy only by round-off (the
    # bug gave relative energy changes of ~1e-10, i.e. E*dm/m)
    assert np.array_equal(part.chi[mask], part_init.chi[mask])
    assert np.array_equal(part.charge_ratio[mask], part_init.charge_ratio[mask])
    assert np.allclose(part.delta[mask], part_init.delta[mask], atol=1e-15, rtol=0)
    assert np.allclose(part.energy[mask], part_init.energy[mask], atol=0, rtol=1e-14)
    assert coll._acc_ionisation_loss == 0
    assert coll._acc_ionisation_loss_sec == 0


# =========================================================================== #
# Ions                                                                        #
# =========================================================================== #

def _os192_reference():
    # Fully stripped Os-192 at LHC rigidity (6.8 Z TeV), with the nuclear mass
    # (atomic mass minus the electrons), as in Geant4
    from xtrack.particles.pdg import get_pdg_id_ion
    mass0 = 191.9614770*931.49410242e6 - 76*0.51099895e6
    return xt.Particles(pdg_id=get_pdg_id_ion(192, 76), q0=76, mass0=mass0, p0c=6.8e12*76)


@pytest.mark.bdsim
@needs_rpyc
def test_ion_electromagnetic_dissociation():
    # At LHC energies (gamma ~ 2900 here), Geant4's EMD cross section is NaN
    # (beta rounds to 1), and no EMD happens. BDSIM uses a patched cross section
    # (G4Fix_EMDissociationCrossSection): Os-192 then loses a neutron (Os-191) in
    # about 20% of the ions crossing 1 mm of tungsten.
    from xtrack.particles.pdg import get_properties_from_pdg_id
    _stop_if_running()
    n_part = 300
    p_ref = _os192_reference()
    coll = xc.BdsimCollimator(length=0.001, jaw=1e-3, material='W')
    xc.bdsim.engine.start(particle_ref=p_ref, elements=coll, relative_energy_cut=1e-3,
                          seed=1993)
    part = xt.Particles(x=np.full(n_part, 1.5e-3), p0c=p_ref.p0c, mass0=p_ref.mass0,
                        q0=p_ref.q0, pdg_id=p_ref.pdg_id[0], _capacity=200*n_part)
    coll.track(part)
    xc.bdsim.engine.stop(clean=True)

    alive = part.state > 0
    for field in ['x', 'px', 'y', 'py', 'zeta', 'delta', 'chi', 'charge_ratio']:
        assert np.all(np.isfinite(getattr(part, field)[alive])), field
    pdg_ids, counts = np.unique(part.pdg_id[alive], return_counts=True)
    AZ = {}
    for pdg_id, count in zip(pdg_ids, counts):
        if pdg_id > 1_000_000_000:
            _, A, Z, _ = get_properties_from_pdg_id(int(pdg_id))
            AZ[(int(A), int(Z))] = AZ.get((int(A), int(Z)), 0) + int(count)
    n_os191 = AZ.get((191, 76), 0)
    n_os190 = AZ.get((190, 76), 0)
    print(f"Os-191: {n_os191}, Os-190: {n_os190}, per ion: {n_os191/n_part:.3f}, "
          f"{n_os190/n_part:.3f}; {len(AZ)} different nuclei")
    assert 0.08 < n_os191/n_part < 0.35
    assert n_os190 > 0
    assert n_os190 < n_os191


@pytest.mark.bdsim
@needs_rpyc
def test_ion_isomers():
    # Geant4 gives PDG IDs of excited ions (isomers) a non-zero last digit, which
    # G4IonTable::GetIon does not accept (G4Exception PART106). Isomers sent to
    # BDSIM are built in their ground state, and returned ions are always in their
    # ground state.
    from xtrack.particles.pdg import get_pdg_id_ion
    _stop_if_running()
    p_ref = _os192_reference()
    coll = xc.BdsimCollimator(length=0.01, jaw=1e-3, material='W')
    xc.bdsim.engine.start(particle_ref=p_ref, elements=coll, relative_energy_cut=1e-3,
                          seed=1993)

    # Fe-61 in isomer level 1, at the same rigidity as the reference, half of
    # them through the gap and half of them into the jaw
    n_part = 200
    pdg_fe61m = get_pdg_id_ion(61, 26) + 1
    m_fe61 = 60.9367462*931.49410242e6 - 26*0.51099895e6
    q_ratio = 26/76
    m_ratio = m_fe61/p_ref.mass0
    x = np.concatenate([np.zeros(n_part//2), np.full(n_part//2, 1.5e-3)])
    part = xt.Particles(x=x, p0c=p_ref.p0c, mass0=p_ref.mass0, q0=p_ref.q0,
                        pdg_id=np.full(n_part, pdg_fe61m), charge_ratio=np.full(n_part, q_ratio),
                        chi=np.full(n_part, q_ratio/m_ratio), delta=np.full(n_part, q_ratio - 1),
                        _capacity=100*n_part)
    coll.track(part)

    used = part.state != xt.particles.particles.LAST_INVALID_STATE
    gap = used & (part.particle_id >= 0) & (part.particle_id < n_part//2)
    alive = part.state > 0
    assert gap.sum() == n_part//2
    # Through the gap: untouched, apart from the PDG ID (now the ground state)
    assert np.all(alive[gap])
    assert np.all(part.pdg_id[gap] == pdg_fe61m - 1)
    # (the mass is Geant4's, within 1e-5 of the one used here)
    assert np.allclose(part.chi[gap], q_ratio/m_ratio, rtol=1e-5)
    assert np.all(part.x[gap] == 0)
    # Into the jaw: tracked through the material
    jaw = used & (part.particle_id >= n_part//2) & (part.particle_id < n_part)
    assert np.sum(part.state[jaw] == xc.headers.particle_states.LOST_ON_MATERIAL) > 0

    # Returned ions are in their ground state, and can be sent back to BDSIM
    assert not np.any((part.pdg_id[alive] > 1_000_000_000) & (part.pdg_id[alive] % 10 != 0))
    assert np.sum(alive & (part.particle_id >= n_part)) > 0
    coll.track(part)
    xc.bdsim.engine.stop(clean=True)


# =========================================================================== #
# Crystals                                                                    #
# =========================================================================== #

def _track_crystal_pencil(crystal, p_ref, n_part, angle=0):
    # Pencil beam (1 um) at the centre of the crystal, parallel to the beam axis.
    # Returns the deflection of the surviving primaries in the bending plane,
    # positive towards the bending side, and the number of them.
    sign = 1 if crystal.side == 'left' else -1
    centre = crystal.jaw_U + sign*crystal.width/2
    pos = np.random.normal(0, 1e-6, n_part)
    perp = np.random.normal(0, 1e-6, n_part)
    coords = dict(x=centre + pos, y=perp) if angle == 0 else dict(x=perp, y=centre + pos)
    part = xt.Particles(p0c=p_ref.p0c, mass0=p_ref.mass0, q0=p_ref.q0, pdg_id=p_ref.pdg_id[0],
                        _capacity=50*n_part, **coords)
    crystal.track(part)
    prim = (part.state > 0) & (part.particle_id < n_part)
    theta = sign*(part.px if angle == 0 else part.py)[prim]
    return theta, int(prim.sum())


_crystal_cases = {
    # species: (reference, particles per orientation, orientations, minimum channelled fraction)
    'proton':   (xt.Particles('proton', p0c=6.8e12), 1000,
                 [(0, 'left'), (0, 'right'), (90, 'left'), (90, 'right')], 0.45),
    # Channelling of ions in the fast simulation is slow (~1 s per ion): few ions
    'Pb208':    (xt.Particles('Pb208', p0c=6.8e12*82, q0=82), 30, [(90, 'right')], 0.3),
    # Negative particles channel much less (and more of them get deflected the other way)
    'electron': (xt.Particles('electron', p0c=120e9), 1000, [(0, 'left')], 0.12),
}

@pytest.mark.bdsim
@needs_rpyc
@pytest.mark.parametrize('species', list(_crystal_cases))
def test_crystal_channelling(species):
    # A 2 mm Si strip crystal (planes (110)), bending 50 urad, hit by a pencil beam
    # aligned with the crystal planes: a large fraction of the beam is channelled,
    # i.e. deflected by the bending angle, towards the bending side of the crystal
    # in its plane, for every orientation.
    p_ref, n_part, orientations, min_channelled = _crystal_cases[species]
    bending_angle = 50e-6
    _stop_if_running()
    crystals = [xc.BdsimCrystal(length=0.002, material='Si', lattice='strip',
                                bending_angle=bending_angle, width=0.002, height=0.01,
                                angle=angle, side=side, jaw=1e-3 if side == 'left' else -1e-3)
                for angle, side in orientations]
    xc.bdsim.engine.particle_ref = p_ref
    xc.bdsim.engine.start(elements=crystals, seed=1993)
    for (angle, side), crystal in zip(orientations, crystals):
        theta, n_alive = _track_crystal_pencil(crystal, p_ref, n_part, angle=angle)
        channelled = np.sum((theta > 0.7*bending_angle) & (theta < 1.3*bending_angle)) / n_part
        print(f"{species}, crystal at angle {angle} on the {side}: {n_alive}/{n_part} "
              f"survived, {channelled:.1%} channelled, median deflection "
              f"{np.median(theta)*1e6:.1f} urad")
        assert n_alive > 0.85*n_part
        assert channelled > min_channelled
        # Deflected towards the bending side: more channelled than the other way
        assert np.sum(theta > 0.7*bending_angle) > 3*np.sum(theta < -0.7*bending_angle)
    xc.bdsim.engine.stop(clean=True)


@pytest.mark.bdsim
@needs_rpyc
def test_crystal_amorphous():
    # The same crystal, but tilted by 1 mrad (far beyond the critical angle of
    # ~2.4 urad): no channelling, only multiple scattering around zero. This checks
    # that the deflection above comes from channelling, and not from the geometry.
    p_ref = xt.Particles('proton', p0c=6.8e12)
    bending_angle = 50e-6
    n_part = 1000
    _stop_if_running()
    crystal = xc.BdsimCrystal(length=0.002, material='Si', lattice='strip',
                              bending_angle=bending_angle, width=0.002, height=0.01,
                              angle=0, side='left', jaw=1e-3, tilt=1e-3)
    xc.bdsim.engine.particle_ref = p_ref
    xc.bdsim.engine.start(elements=crystal, seed=1993)
    theta, n_alive = _track_crystal_pencil(crystal, p_ref, n_part)
    xc.bdsim.engine.stop(clean=True)
    channelled = np.sum((theta > 0.7*bending_angle) & (theta < 1.3*bending_angle)) / n_part
    print(f"Amorphous: {n_alive}/{n_part} survived, {channelled:.1%} channelled, "
          f"median deflection {np.median(theta)*1e6:.2f} urad, rms {np.std(theta)*1e6:.2f} urad")
    assert n_alive > 0.95*n_part
    assert channelled < 0.01
    assert abs(np.median(theta)) < 1e-6
    assert np.std(theta) < 10e-6


# =========================================================================== #
# Installation and tracking routes                                            #
# =========================================================================== #

@pytest.mark.bdsim
@needs_rpyc
def test_install_and_track_routes():
    # The same collimator, seed and beam give the same particles, however the
    # element is installed and tracked:
    #   - reference: given at start, tracked with element.track
    #   - in a line: installed from the line at start, tracked with line.track
    #   - installed while the engine is running (after another element)
    #   - as a generic BdsimElement, with the BDSIM parameters of the collimator
    #   - the raw BDSIM link call (as done by track_core), before Xcoll's bookkeeping
    from xcoll.scattering_routines.bdsim.engine_server import (pack_arrays, unpack_arrays,
                                                               PARTICLE_FIELDS_IN)
    from xtrack.particles.particles import LAST_INVALID_STATE
    n_part = 1000
    seed = 7
    _stop_if_running()
    xc.bdsim.engine.particle_ref = particle_ref
    x = np.random.normal(1.1e-3, 1e-4, n_part)

    def new_coll():
        return xc.BdsimCollimator(length=0.6, jaw=1e-3, angle=30, material='Ti')

    def new_beam():
        return xp.build_particles(x=x, y=np.full(n_part, 0.5e-3), particle_ref=particle_ref,
                                  _capacity=8*n_part)

    fields = ['x', 'px', 'y', 'py', 'zeta', 'delta', 'ptau', 'chi', 'charge_ratio', 's',
              'pdg_id', 'particle_id', 'parent_particle_id', 'state', 'at_turn']
    def assert_same(part, ref, skip=(), atol=0):
        for ff in fields:
            if ff in skip:
                continue
            if atol > 0 and getattr(ref, ff).dtype.kind == 'f':
                assert np.allclose(getattr(part, ff), getattr(ref, ff), atol=atol, rtol=0,
                                   equal_nan=True), ff
            else:
                assert np.array_equal(getattr(part, ff), getattr(ref, ff),
                                      equal_nan=getattr(ref, ff).dtype.kind == 'f'), ff

    # Reference
    coll = new_coll()
    xc.bdsim.engine.start(elements=coll, seed=seed)
    ref = new_beam()
    coll.track(ref)
    xc.bdsim.engine.stop(clean=True)
    spec = coll._to_bdsim_element()
    survived = (ref.state > 0) & (ref.particle_id < n_part)
    assert 0 < survived.sum() < n_part
    assert (ref.particle_id >= n_part).sum() > 0

    # In a line. After a full turn of the line, xtrack resets s and increases at_turn
    coll = new_coll()
    line = xt.Line(elements=[coll], element_names=['coll'])
    line.particle_ref = particle_ref
    line.build_tracker()
    xc.bdsim.engine.start(line=line, seed=seed)
    line.scattering.enable()
    part = new_beam()
    line.track(part)
    line.scattering.disable()
    xc.bdsim.engine.stop(clean=True)
    assert_same(part, ref, skip=['s', 'at_turn'])
    alive = part.state > 0
    assert np.all(part.s[alive] == 0) and np.all(part.at_turn[alive] == 1)

    # Installed while running, after another element (its position in the BDSIM
    # beamline differs, which gives rounding differences only)
    other = xc.BdsimCollimator(length=0.3, jaw=5e-3, material='Cu')
    coll = new_coll()
    xc.bdsim.engine.start(elements=other, seed=seed)
    xc.bdsim.engine.install(coll)
    assert len(xc.bdsim.engine._link_ids) == 2
    # A raw bdsim.Element cannot be sent to the BDSIM process
    import bdsim
    with pytest.raises(TypeError, match="re-entry protection"):
        xc.bdsim.engine.install(bdsim.Element())
    part = new_beam()
    coll.track(part)
    xc.bdsim.engine.stop(clean=True)
    assert_same(part, ref, atol=1e-12)

    # Generic element with the BDSIM parameters of the collimator
    params = {kk: vv for kk, vv in spec.values if kk not in ['l', 'material']}
    generic = xc.BdsimElement(length=coll.length, bdsim_type='jcol', material='Ti',
                              bdsim_params=params)
    xc.bdsim.engine.start(elements=generic, seed=seed)
    part = new_beam()
    generic.track(part)
    xc.bdsim.engine.stop(clean=True)
    assert_same(part, ref)

    # Raw link call: same survivors and losses (marked -333 by BDSIM) as the
    # reference, and the same coordinates after the drift done by track_post
    coll = new_coll()
    xc.bdsim.engine.start(elements=coll, seed=seed)
    part = new_beam()
    coll._drift(part, -coll.length_front)       # as track_pre
    link_id = xc.bdsim.engine._link_ids[coll.geant4_id]
    raw = unpack_arrays(xc.bdsim.engine._link.track(link_id, coll.geant4_id,
                                                    pack_arrays(part, PARTICLE_FIELDS_IN)))
    xc.bdsim.engine.stop(clean=True)
    raw_state = raw['state'][:n_part]           # the primaries keep their slots
    ref_state = np.zeros(n_part, dtype=int)
    mask = (ref.particle_id >= 0) & (ref.particle_id < n_part) & (ref.state != LAST_INVALID_STATE)
    ref_state[ref.particle_id[mask]] = ref.state[mask]
    assert np.all((raw_state == 1) == (ref_state > 0))
    # A lost primary that deposited less than its rest mass becomes a virtual particle
    states = xc.headers.particle_states
    assert np.all((raw_state == -333) == np.isin(ref_state, [states.LOST_ON_MATERIAL,
                                                             states.VIRTUAL_ENERGY]))
    ref_x = np.full(n_part, np.nan)
    mask &= ref.state > 0
    ref_x[ref.particle_id[mask]] = ref.x[mask]
    raw_x = raw['x'][:n_part] - coll.length_back*raw['px'][:n_part]/(1 + raw['delta'][:n_part])
    assert np.allclose(raw_x[raw_state == 1], ref_x[raw_state == 1], atol=1e-12, rtol=0)
    # New particles are written into free slots, and only get an ID in track_core
    # (only the particle types requested in the physics settings are kept)
    new_slots = (raw['state'] != LAST_INVALID_STATE) & (part.state == LAST_INVALID_STATE)
    returned = xc.bdsim.engine._physics_settings.mask_particle_return_types(
                    raw['pdg_id'][new_slots], raw['charge_ratio'][new_slots]*part.q0)
    assert returned.sum() == (ref.particle_id >= n_part).sum()


# =========================================================================== #
# Line with crystals and collimators in all orientations                      #
# =========================================================================== #

@pytest.mark.bdsim
@needs_rpyc
def test_line_crystals_collimators():
    # Four crystals (one per direction, forming a cross around the beam axis),
    # followed by a horizontal and a vertical collimator:
    #   1 m drift | 4 crystals (2 mm Si) | 10 m drift | H coll (1 m W) | V coll (1 m W)
    # The crystals are 2 mm wide and high, with their inner face at 1 mm:
    #   crystal_xp: x in [+1, +3] mm, |y| < 1 mm, bends towards +x
    #   crystal_xm: x in [-3, -1] mm, |y| < 1 mm, bends towards -x
    #   crystal_yp: y in [+1, +3] mm, |x| < 1 mm, bends towards +y
    #   crystal_ym: y in [-3, -1] mm, |x| < 1 mm, bends towards -y
    from xtrack.particles.particles import LAST_INVALID_STATE
    bending_angle = 50e-6
    width = 0.002
    jaw = 0.001
    _stop_if_running()

    def crystal(angle, side):
        return xc.BdsimCrystal(length=0.002, material='Si', lattice='strip',
                               bending_angle=bending_angle, width=width, height=width,
                               angle=angle, side=side, jaw=jaw if side == 'left' else -jaw)
    elements = {
        'drift_1':    xt.Drift(length=1.0),
        'crystal_xp': crystal(0, 'left'),
        'crystal_xm': crystal(0, 'right'),
        'crystal_yp': crystal(90, 'left'),
        'crystal_ym': crystal(90, 'right'),
        'drift_2':    xt.Drift(length=10.0),
        'coll_h':     xc.BdsimCollimator(length=1.0, jaw=jaw, angle=0,  material='W'),
        'coll_v':     xc.BdsimCollimator(length=1.0, jaw=jaw, angle=90, material='W'),
    }
    line = xt.Line(elements=list(elements.values()), element_names=list(elements.keys()))
    line.particle_ref = particle_ref
    line.build_tracker()
    names = list(line.element_names)
    xc.bdsim.engine.start(line=line, seed=1993)

    # Beamlets at the centre of each crystal: (x, y, bending plane)
    centre = jaw + width/2
    beamlets = {'crystal_xp': ( centre, 0., 'x'), 'crystal_xm': (-centre, 0., 'x'),
                'crystal_yp': (0.,  centre, 'y'), 'crystal_ym': (0., -centre, 'y')}
    def beam(x0, y0, n_part):
        return xt.Particles(x=x0 + np.random.normal(0, 1e-6, n_part),
                            y=y0 + np.random.normal(0, 1e-6, n_part),
                            p0c=particle_ref.p0c, pdg_id=particle_ref.pdg_id[0],
                            _capacity=50*n_part)

    # No leakage between elements: a beamlet through a crystal it does not hit is
    # untouched (up to rounding), and does not create anything
    n_part = 300
    for beamlet, (x0, y0, _) in beamlets.items():
        for other in beamlets:
            if other == beamlet:
                continue
            part = beam(x0, y0, n_part)
            part_init = part.copy()
            line.track(part, ele_start=names.index(other), ele_stop=names.index(other) + 1)
            assert np.all(part.state[:n_part] == 1)
            assert np.all(part.state[n_part:] == LAST_INVALID_STATE)
            assert np.all(part.particle_id[:n_part] == part_init.particle_id[:n_part])
            for field in ['px', 'py', 'delta']:
                assert np.array_equal(getattr(part, field)[:n_part],
                                      getattr(part_init, field)[:n_part]), (beamlet, other, field)
            for field in ['x', 'y']:
                assert np.allclose(getattr(part, field)[:n_part], getattr(part_init, field)[:n_part],
                                   atol=1e-15, rtol=0), (beamlet, other, field)
            assert np.allclose(part.zeta[:n_part], part_init.zeta[:n_part], atol=1e-10, rtol=0)

    # Each crystal channels in its own plane, towards its own side, and the beamlet
    # is lost in the collimator of that plane
    n_part = 500
    for beamlet, (x0, y0, plane) in beamlets.items():
        part = beam(x0, y0, n_part)
        line.track(part, ele_stop='drift_2')
        prim = (part.state > 0) & (part.particle_id < n_part)
        sign = 1 if x0 + y0 > 0 else -1
        theta = sign*(part.px if plane == 'x' else part.py)[prim]
        theta_other = (part.py if plane == 'x' else part.px)[prim]
        channelled = np.sum((theta > 0.7*bending_angle) & (theta < 1.3*bending_angle)) / n_part
        print(f"{beamlet}: {channelled:.1%} channelled, median {np.median(theta)*1e6:.1f} urad, "
              f"rms in the other plane {np.std(theta_other)*1e6:.2f} urad")
        assert channelled > 0.45
        assert np.std(theta_other) < 1e-6

        line.track(part, ele_start='drift_2')
        lost = (part.particle_id < n_part) & (part.state < 0) & (part.state != LAST_INVALID_STATE)
        coll = 'coll_h' if plane == 'x' else 'coll_v'
        assert np.all(part.at_element[lost] == names.index(coll))
        assert lost.sum() > 0.95*n_part

    # A beam through the holes between the crystals and through the collimator
    # gaps is untouched: the same as a drift (up to rounding)
    n_part = 1000
    part = xt.Particles(x=np.random.uniform(-0.8e-3, 0.8e-3, n_part),
                        y=np.random.uniform(-0.8e-3, 0.8e-3, n_part),
                        px=np.random.uniform(-1e-6, 1e-6, n_part),
                        py=np.random.uniform(-1e-6, 1e-6, n_part),
                        p0c=particle_ref.p0c, pdg_id=particle_ref.pdg_id[0], _capacity=2*n_part)
    part_drift = part.copy()
    line.track(part)
    xc.bdsim.engine.stop(clean=True)
    drift = xt.Drift(length=line.get_length())
    drift.model = 'exact'
    drift.track(part_drift)
    assert np.all(part.state[:n_part] == 1)
    assert np.all(part.state[n_part:] == LAST_INVALID_STATE)
    assert np.array_equal(part.particle_id, part_drift.particle_id)
    assert np.allclose(part.px[:n_part], part_drift.px[:n_part], atol=1e-18, rtol=0)
    assert np.allclose(part.py[:n_part], part_drift.py[:n_part], atol=1e-18, rtol=0)
    assert np.allclose(part.x[:n_part], part_drift.x[:n_part], atol=1e-11, rtol=0)
    assert np.allclose(part.y[:n_part], part_drift.y[:n_part], atol=1e-11, rtol=0)
    assert np.allclose(part.zeta[:n_part], part_drift.zeta[:n_part], atol=1e-7, rtol=0)
