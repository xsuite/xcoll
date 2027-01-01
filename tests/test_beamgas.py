# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import json
import warnings

import numpy as np
import pandas as pd
import pytest
from scipy import constants as sc
from scipy.integrate import quad

import xtrack as xt
import xcoll as xc
from xcoll.beamgas.cross_sections import (
    BremsstrahlungCalculator, CoulombScatteringCalculator, ElementData,
    ALPHA, CLASSICAL_ELECTRON_RADIUS, ELECTRON_MASS_EV
)


pytestmark = pytest.mark.xcother

#############################################################
# Shared parameters
#############################################################
NEMITT_X = 1e-5
NEMITT_Y = 1e-7
SIGMA_Z = 4e-3
SIGMA_DELTA = 1e-3
BUNCH_INTENSITY = 4e9
P0C = 1e9

# N2 at 1e-7 mbar and room temperature, as atomic density
ATOMIC_DENSITY = 2 * 1e-7 * 1e2 / (sc.Boltzmann * 293.15)


#############################################################
# Module-level fixture: toy ring with beam-gas scattering centres
#############################################################
@pytest.fixture(scope='module')
def toy_ring():
    """
    Build a FODO-like toy ring with BeamGasMarker elements and apertures.

    Yields a dict with keys ``line``, ``gas_density`` and ``twiss``.
    """
    env = xt.Environment()
    line = env.new_line(components=[
        env.new('mqf.1', xt.Quadrupole, length=0.3, k1=0.1),
        env.new('d1.1', xt.Drift, length=1),
        env.new('mb1.1', xt.Bend, length=3, angle=np.pi/2),
        env.new('d2.1', xt.Drift, length=1),
        env.new('mqd.1', xt.Quadrupole, length=0.3, k1=-0.7),
        env.new('d3.1', xt.Drift, length=1),
        env.new('mb2.1', xt.Bend, length=3, angle=np.pi/2),
        env.new('d4.1', xt.Drift, length=1),
        env.new('mqf.2', xt.Quadrupole, length=0.3, k1=0.1),
        env.new('d1.2', xt.Drift, length=1),
        env.new('mb1.2', xt.Bend, length=3, angle=np.pi/2),
        env.new('d2.2', xt.Drift, length=1),
        env.new('mqd.2', xt.Quadrupole, length=0.3, k1=-0.7),
        env.new('d3.2', xt.Drift, length=1),
        env.new('mb2.2', xt.Bend, length=3, angle=np.pi/2),
        env.new('d4.2', xt.Drift, length=1),
    ])
    line.set_particle_ref('electron', p0c=P0C)
    line.configure_bend_model(core='full', edge=None)

    circumference = line.get_length()
    placements = []
    for ii, ss in enumerate(np.linspace(0, circumference, 9)[1:]):
        env.elements[f'BeamGasMarker.{ii}'] = xc.BeamGasMarker()
        placements.append(env.place(f'BeamGasMarker.{ii}', at=ss))
    line.insert(placements)

    tab = line.get_table()
    needs_aperture = tab.rows.match_not(
        element_type='Drift.*|Marker|BeamGasMarker|').name
    env.new('aper', xt.LimitRect, min_x=-0.04, max_x=0.04,
            min_y=-0.04, max_y=0.04)
    placements = []
    for nn in needs_aperture:
        env.new(f'{nn}_aper_entry', 'aper')
        env.new(f'{nn}_aper_exit', 'aper')
        placements.append(env.place(f'{nn}_aper_entry', at=f'{nn}@start'))
        placements.append(env.place(f'{nn}_aper_exit', at=f'{nn}@end'))
    line.insert(placements)
    line.build_tracker()
    twiss = line.twiss(method='4d')

    tab = line.get_table()
    tt = tab.rows[tab.element_type == 'BeamGasMarker']
    gas_density = xt.Table({
        'name': tt.name,
        's': tt.s,
        'N': np.ones(len(tt.name))*ATOMIC_DENSITY,
    })

    yield {'line': line, 'gas_density': gas_density, 'twiss': twiss}


def configure(toy_ring, line=None, **kwargs):
    """Configure the beam-gas markers of the toy ring with its defaults."""
    config = dict(process='bremsstrahlung', bremsstrahlung_energy_cut=1e6,
                  n_scattering_events=200, seed=1997,
                  gas_density=toy_ring['gas_density'],
                  twiss=toy_ring['twiss'], nemitt_x=NEMITT_X,
                  nemitt_y=NEMITT_Y, sigma_z=SIGMA_Z,
                  sigma_delta=SIGMA_DELTA, bunch_intensity=BUNCH_INTENSITY,
                  method='4d', verbose=False)
    config.update(kwargs)
    line = toy_ring['line'] if line is None else line
    line.xcoll.beamgas.configure(**config)
    return line


def markers(line):
    return line.xcoll.beamgas.marker_names


#############################################################
# Atomic data
#############################################################
class TestElementData:

    @pytest.mark.xcother
    def test_known_elements(self):
        for Z, symbol, A in [(1, 'H', 1), (6, 'C', 12), (7, 'N', 14),
                             (8, 'O', 16), (18, 'Ar', 40)]:
            data = ElementData(Z)
            assert data.symbol == symbol
            assert data.A == A

    @pytest.mark.xcother
    def test_raises_out_of_range(self):
        with pytest.raises(ValueError):
            ElementData(0)
        with pytest.raises(ValueError):
            ElementData(55)

    @pytest.mark.xcother
    def test_low_z_uses_dirac_fock_logarithms(self):
        # Below Z=5 the tabulated Dirac-Fock values must be used, and they
        # differ from the Thomas-Fermi expression
        for Z in (1, 2, 3, 4):
            data = ElementData(Z)
            assert not np.isclose(data.f_el,
                                  np.log(184.15) - np.log(Z)/3, rtol=1e-3)
        for Z in (5, 7, 18):
            data = ElementData(Z)
            assert np.isclose(data.f_el, np.log(184.15) - np.log(Z)/3)


#############################################################
# Cross sections
#############################################################
class TestCoulombCrossSection:

    @staticmethod
    def _quad_xsec(calc):
        """Integrate the calculator's own dsigma/dz independently, with quad.

        The integrand is sharply peaked at small z, so it is integrated in
        log(z), where it is a smooth bump.
        """
        z1, z2 = calc._z_lim
        value, _ = quad(lambda t: calc._dxsec_dz(np.exp(t))*np.exp(t),
                        np.log(z1), np.log(z2),
                        epsabs=0, epsrel=1e-12, limit=400)
        return value

    @pytest.mark.xcother
    @pytest.mark.parametrize('Z', [1, 6, 7, 18, 54])
    @pytest.mark.parametrize('theta_lim', [(1e-5, 50e-3), (20e-3, 200e-3),
                                           (0.1, np.pi)])
    def test_xsec_matches_numerical_integral(self, Z, theta_lim):
        # compute_xsec must integrate exactly the dsigma/dz that the sampler
        # weights with -- including the Mott ratio and the nuclear form
        # factor, which suppress the cross section by tens of percent at
        # large angles for heavy species
        calc = CoulombScatteringCalculator(Z, P0C, q0=-1.0,
                                           theta_lim=theta_lim)
        assert np.isclose(calc.compute_xsec(), self._quad_xsec(calc),
                          rtol=1e-10)

    @pytest.mark.xcother
    @pytest.mark.parametrize('Z,theta_lim', [(7, (1e-3, 50e-3)),
                                             (54, (20e-3, 200e-3))])
    def test_importance_weights_are_normalised(self, Z, theta_lim):
        # Weights are normalised to compute_xsec, so their mean is one
        calc = CoulombScatteringCalculator(Z, P0C, q0=-1.0,
                                           theta_lim=theta_lim)
        rng = np.random.default_rng(0)
        _, weight = calc.sample_theta(400_000, rng)
        assert np.isclose(weight.mean(), 1.0,
                          atol=5*weight.std()/np.sqrt(weight.size))

    @pytest.mark.xcother
    def test_sampled_distribution_matches_cross_section(self):
        calc = CoulombScatteringCalculator(7, P0C, q0=-1.0,
                                           theta_lim=(1e-3, 50e-3))
        rng = np.random.default_rng(0)
        theta, weight = calc.sample_theta(400_000, rng)

        # The weighted sample must reproduce the fraction of the cross section
        # contained in any sub-range of theta
        z = 1.0 - np.cos(theta)
        z1, z2 = calc._z_lim
        total = self._quad_xsec(calc)
        for z_cut in (z1*10, np.sqrt(z1*z2), z2/10):
            observed = weight[z < z_cut].sum()/weight.size
            partial, _ = quad(
                lambda t: calc._dxsec_dz(np.exp(t))*np.exp(t),
                np.log(z1), np.log(z_cut), epsabs=0, epsrel=1e-12, limit=400)
            assert np.isclose(observed, partial/total, rtol=0.02)

    @pytest.mark.xcother
    def test_mott_correction_sign_flips_with_charge(self):
        electron = CoulombScatteringCalculator(7, P0C, q0=-1.0,
                                               theta_lim=(8e-3, 20e-3))
        positron = CoulombScatteringCalculator(7, P0C, q0=+1.0,
                                               theta_lim=(8e-3, 20e-3))
        z = np.array([1.0 - np.cos(1e-2)])
        # McKinley-Feshbach enhances the cross section for electrons
        assert electron._mott_ratio(z)[0] > 1.0
        assert positron._mott_ratio(z)[0] < 1.0
        # ... and the total cross section now carries that charge dependence,
        # since compute_xsec integrates the Mott-corrected dsigma/dz
        assert electron.compute_xsec() > positron.compute_xsec()

    @pytest.mark.xcother
    def test_deflection_conserves_momentum_modulus(self):
        calc = CoulombScatteringCalculator(7, P0C, q0=-1.0,
                                           theta_lim=(8e-3, 20e-3))
        rng = np.random.default_rng(1)
        n = 5000
        px = rng.normal(0, 1e-5, n)
        py = rng.normal(0, 1e-5, n)
        delta = rng.normal(0, 1e-3, n)
        sample = calc.sample_deflections(px, py, delta, rng)

        # Elastic scattering: delta is unchanged
        assert np.array_equal(sample.delta, delta)
        # The angle between the incoming and outgoing momentum is theta
        pz_in = np.sqrt((1 + delta)**2 - px**2 - py**2)
        pz_out = np.sqrt((1 + sample.delta)**2 - sample.px**2 - sample.py**2)
        cos_angle = ((px*sample.px + py*sample.py + pz_in*pz_out)
                     / ((1 + delta)*(1 + sample.delta)))
        assert np.allclose(np.arccos(np.clip(cos_angle, -1, 1)), sample.theta,
                           atol=1e-9)

    @pytest.mark.xcother
    def test_small_angles_keep_full_precision(self):
        # 1 - cos(theta) is exactly zero below theta ~ 1e-8, so the window
        # and the sampled angles must be computed without it
        calc = CoulombScatteringCalculator(7, P0C, q0=-1.0,
                                           theta_lim=(1e-10, 1e-3))
        assert np.isclose(calc._z_lim[0], 0.5e-20, rtol=1e-12)
        assert np.isfinite(calc.xsec) and calc.xsec > 0
        theta, weight = calc.sample_theta(100_000, np.random.default_rng(0))
        assert theta.min() >= 1e-10*(1 - 1e-12)
        assert theta.max() <= 1e-3*(1 + 1e-12)
        assert np.all(np.isfinite(weight))
        # Below the screening angle the cross section is flat in z, so
        # lowering theta_min further only adds a negligible amount
        wider = CoulombScatteringCalculator(7, P0C, q0=-1.0,
                                            theta_lim=(1e-12, 1e-3))
        assert np.isclose(wider.xsec, calc.xsec, rtol=1e-6)

    @pytest.mark.xcother
    def test_raises_on_invalid_theta_range(self):
        with pytest.raises(ValueError):
            CoulombScatteringCalculator(7, P0C, theta_lim=(2e-2, 1e-3))
        with pytest.raises(ValueError):
            CoulombScatteringCalculator(7, P0C, theta_lim=(0.0, 1e-3))


class TestBremsstrahlungCrossSection:

    @pytest.mark.xcother
    @pytest.mark.parametrize('Z', [1, 6, 7, 18])
    def test_xsec_matches_numerical_integral(self, Z):
        calc = BremsstrahlungCalculator(Z, P0C, energy_cut=1e6)
        etot = np.sqrt(P0C**2 + xt.ELECTRON_MASS_EV**2)
        prefactor = 16*ALPHA*CLASSICAL_ELECTRON_RADIUS**2*Z**2/3

        # The Gauss-Legendre scheme integrates over alpha = log(k/etot)
        numerical, _ = quad(
            lambda a: calc._compute_dxsec(np.exp(a)*etot),
            np.log(calc.energy_cut/etot), np.log(calc.ekin/etot),
            epsabs=0, epsrel=1e-10)
        assert np.isclose(calc.compute_xsec(), prefactor*numerical, rtol=1e-6)

    @pytest.mark.xcother
    def test_sampled_spectrum_matches_cross_section(self):
        calc = BremsstrahlungCalculator(7, P0C, energy_cut=1e6)
        rng = np.random.default_rng(0)
        k = calc.sample_photon_energies(200_000, rng)

        etot = np.sqrt(P0C**2 + xt.ELECTRON_MASS_EV**2)
        norm, _ = quad(lambda a: calc._compute_dxsec(np.exp(a)*etot),
                       np.log(calc.energy_cut/etot), np.log(calc.ekin/etot),
                       epsabs=0, epsrel=1e-10)
        for k_cut in (1e7, 1e8, 5e8):
            observed = np.mean(k < k_cut)
            expected, _ = quad(
                lambda a: calc._compute_dxsec(np.exp(a)*etot),
                np.log(calc.energy_cut/etot), np.log(k_cut/etot),
                epsabs=0, epsrel=1e-10)
            assert np.isclose(observed, expected/norm, rtol=0.02)

    @pytest.mark.xcother
    @pytest.mark.parametrize('Z', [1, 7, 18, 54])
    def test_screening_variables_are_dimensionless(self, Z):
        # The Tsai screening variables are
        #   gamma   = 100 m_e k / (E (E-k) Z^(1/3))
        #   epsilon = gamma / Z^(1/3)
        # which are dimensionless only if m_e and the energies share a unit.
        # Everything here is in eV, so the prefactors must carry m_e in eV;
        # a stray eV->MeV conversion would make them 1e6 too small and pin
        # the screening functions to the complete-screening limit.
        calc = BremsstrahlungCalculator(Z, P0C, energy_cut=1e6)
        etot = calc.ekin + ELECTRON_MASS_EV
        k = 0.99*etot
        dum1 = (k/etot)/(etot - k)
        expected_gamma = 100*ELECTRON_MASS_EV*k/(etot*(etot - k)*np.cbrt(Z))
        assert np.isclose(dum1*calc.element_data.gamma_factor, expected_gamma,
                          rtol=1e-12)
        assert np.isclose(dum1*calc.element_data.epsilon_factor,
                          expected_gamma/np.cbrt(Z), rtol=1e-12)
        # ... and at the tip of the spectrum screening must actually bite
        assert expected_gamma > 1.0

    @pytest.mark.xcother
    def test_screening_suppresses_the_hard_tip(self):
        # Screening only matters where gamma is O(1), i.e. y -> 1. Check the
        # differential cross section is pushed below its complete-screening
        # (gamma = 0) value there, and is untouched at small y.
        calc = BremsstrahlungCalculator(7, P0C, energy_cut=1e6)
        etot = calc.ekin + ELECTRON_MASS_EV
        complete_screening = (calc.element_data.f_Z_factor_1,
                              calc.element_data.f_Z_factor_2)

        def unscreened(y):
            dum0 = (1 - y) + 0.75*y**2
            return dum0*complete_screening[0] + (1 - y)*complete_screening[1]

        for y, expected_ratio in [(1e-3, 1.0), (0.99, 0.75)]:
            ratio = calc._compute_dxsec(y*etot)/unscreened(y)
            if expected_ratio == 1.0:
                assert np.isclose(ratio, 1.0, rtol=1e-3)
            else:
                assert ratio < expected_ratio

    @pytest.mark.xcother
    def test_sampled_energies_within_bounds(self):
        calc = BremsstrahlungCalculator(7, P0C, energy_cut=1e6)
        rng = np.random.default_rng(2)
        k = calc.sample_photon_energies(50_000, rng)
        assert k.min() >= calc.energy_cut
        assert k.max() <= calc.ekin

    @pytest.mark.xcother
    def test_deflection_conserves_energy(self):
        calc = BremsstrahlungCalculator(7, P0C, energy_cut=1e6)
        rng = np.random.default_rng(3)
        n = 5000
        px = np.zeros(n)
        py = np.zeros(n)
        delta = np.zeros(n)
        sample = calc.sample_deflections(px, py, delta, rng)

        # The particle always loses momentum, and the loss is bounded by the
        # photon energy (equality only for exactly collinear emission)
        assert np.all(sample.delta < 0)
        momentum_loss = -sample.delta*P0C
        assert np.all(momentum_loss <= sample.photon_energy*(1 + 1e-9))

        # Exact vector momentum conservation: starting along z with p = p0c,
        # |p_out| = sqrt(p0c^2 - 2 k p0c cos(theta) + k^2). Asserting this
        # rather than momentum_loss == photon_energy matters at the tip of
        # the spectrum, where p0c - k -> 0 and the transverse recoil is no
        # longer a negligible correction.
        kk = sample.photon_energy/P0C
        expected = np.sqrt(1.0 - 2.0*kk*np.cos(sample.theta) + kk**2)
        assert np.allclose(1.0 + sample.delta, expected, rtol=1e-12)

        # Away from the tip the loss is the photon energy to good accuracy
        soft = sample.photon_energy < 0.9*(calc.ekin + ELECTRON_MASS_EV)
        assert np.allclose(momentum_loss[soft], sample.photon_energy[soft],
                           rtol=1e-3)
        # Bremsstrahlung is sampled without biasing
        assert np.all(sample.weight == 1.0)

    @pytest.mark.xcother
    def test_raises_on_invalid_energy_cut(self):
        with pytest.raises(ValueError):
            BremsstrahlungCalculator(7, P0C, energy_cut=-1.0)
        with pytest.raises(ValueError):
            BremsstrahlungCalculator(7, P0C, energy_cut=1e12)


#############################################################
# Configuration inputs
#############################################################
class TestConfigureInputs:

    @pytest.mark.xcother
    def test_normalised_emittances(self, toy_ring):
        line = configure(toy_ring)
        beta0 = line.particle_ref.beta0[0]
        gamma0 = line.particle_ref.gamma0[0]
        for nn in markers(line):
            assert np.isclose(line[nn].gemitt_x, NEMITT_X/(beta0*gamma0))
            assert np.isclose(line[nn].gemitt_y, NEMITT_Y/(beta0*gamma0))

    @pytest.mark.xcother
    def test_geometric_emittances(self, toy_ring):
        line = configure(toy_ring, nemitt_x=None, nemitt_y=None,
                         gemitt_x=1e-9, gemitt_y=1e-11)
        for nn in markers(line):
            assert np.isclose(line[nn].gemitt_x, 1e-9)
            assert np.isclose(line[nn].gemitt_y, 1e-11)

    @pytest.mark.xcother
    @pytest.mark.parametrize('missing_key', ['gas_density', 'sigma_z',
                                             'sigma_delta',
                                             'n_scattering_events'])
    def test_raises_on_missing_required_kwarg(self, toy_ring, missing_key):
        with pytest.raises(ValueError, match=missing_key):
            configure(toy_ring, **{missing_key: None})

    @pytest.mark.xcother
    def test_raises_on_invalid_process(self, toy_ring):
        with pytest.raises(ValueError, match='bremsstrahlung'):
            configure(toy_ring, process='compton')

    @pytest.mark.xcother
    def test_raises_on_both_nemitt_and_gemitt(self, toy_ring):
        with pytest.raises(ValueError, match='not both'):
            configure(toy_ring, gemitt_x=1e-9, gemitt_y=1e-11)

    @pytest.mark.xcother
    def test_raises_on_neither_nemitt_nor_gemitt(self, toy_ring):
        with pytest.raises(ValueError, match='must provide'):
            configure(toy_ring, nemitt_x=None, nemitt_y=None)

    @pytest.mark.xcother
    def test_raises_on_wrong_gas_density_type(self, toy_ring):
        with pytest.raises(TypeError):
            configure(toy_ring, gas_density={'s': [0.0], 'N': [1e15]})

    @pytest.mark.xcother
    def test_raises_on_gas_density_without_species(self, toy_ring):
        with pytest.raises(ValueError):
            configure(toy_ring, gas_density=xt.Table(
                {'name': np.array(['a', 'b']), 's': np.array([0.0, 1.0])}))

    @pytest.mark.xcother
    @pytest.mark.parametrize('bad_value', [np.nan, np.inf, -1.0])
    def test_raises_on_bad_density_values(self, toy_ring, bad_value):
        gd = toy_ring['gas_density']
        with pytest.raises(ValueError):
            configure(toy_ring, gas_density=xt.Table(
                {'name': gd.name, 's': gd.s,
                 'N': np.full(len(gd.s), bad_value)}))

    @pytest.mark.xcother
    def test_raises_on_unknown_gas_species(self, toy_ring):
        gd = toy_ring['gas_density']
        with pytest.raises(ValueError):
            configure(toy_ring, gas_density=xt.Table(
                {'name': gd.name, 's': gd.s,
                 'Zz': np.ones(len(gd.s))*ATOMIC_DENSITY}))

    @pytest.mark.xcother
    def _line_with_particle_ref(self, toy_ring, particle_ref):
        line = toy_ring['line'].copy()
        line.particle_ref = particle_ref
        return line

    @pytest.mark.xcother
    def test_raises_on_non_lepton_beam(self, toy_ring):
        line = self._line_with_particle_ref(
            toy_ring, xt.Particles(pdg_id=2212, p0c=1e12))
        with pytest.raises(ValueError, match='electron and positron'):
            configure(toy_ring, line=line)

    @pytest.mark.xcother
    def test_raises_when_pdg_id_not_set(self, toy_ring):
        # An electron built without a PDG id: right mass, but the beam-gas
        # models cannot tell an electron from a positron
        line = self._line_with_particle_ref(
            toy_ring, xt.Particles(mass0=xt.ELECTRON_MASS_EV, q0=-1.0,
                                   p0c=P0C))
        with pytest.raises(ValueError, match='no PDG id'):
            configure(toy_ring, line=line)

    @pytest.mark.xcother
    def test_raises_on_charge_inconsistent_with_pdg_id(self, toy_ring):
        line = self._line_with_particle_ref(
            toy_ring, xt.Particles(pdg_id=11, mass0=xt.ELECTRON_MASS_EV,
                                   q0=+1.0, p0c=P0C))
        with pytest.raises(ValueError, match='q0'):
            configure(toy_ring, line=line)

    @pytest.mark.xcother
    def test_accepts_electrons_and_positrons(self, toy_ring):
        mean_free_path = {}
        for name, pdg_id in (('electron', 11), ('positron', -11)):
            line = toy_ring['line'].copy()
            line.set_particle_ref(name, p0c=P0C)
            configure(toy_ring, line=line, process='coulomb',
                      n_scattering_events=10)
            nn = markers(line)[0]
            particles = line.xcoll.beamgas.generate(at=nn)
            assert np.all(particles.pdg_id[particles.state > 0] == pdg_id)
            mean_free_path[name] = line[nn].mean_free_path
        # q0 is taken from the PDG id, and drives the Mott term
        assert mean_free_path['electron'] != mean_free_path['positron']

    @pytest.mark.xcother
    def test_raises_when_no_beamgas_elements(self, toy_ring):
        line = xt.Line(elements=[xt.Drift(length=1.0)])
        line.set_particle_ref('electron', p0c=P0C)
        with pytest.raises(ValueError, match='does not contain'):
            configure(toy_ring, line=line)


#############################################################
# Configuration of the markers
#############################################################
class TestConfigure:

    @pytest.fixture(autouse=True)
    def _configure(self, toy_ring):
        self.toy_ring = toy_ring
        self.line = configure(toy_ring)
        self.xsec = BremsstrahlungCalculator(7, P0C,
                                             energy_cut=1e6).compute_xsec()

    @pytest.mark.xcother
    def test_sections_cover_the_whole_line(self):
        table = self.line.xcoll.beamgas.analyse().local_rates
        assert np.isclose(table.ds.sum(), self.line.get_length())

    @pytest.mark.xcother
    def test_all_elements_are_configured(self):
        for nn in markers(self.line):
            elem = self.line[nn]
            assert elem.p0c > 0
            assert elem.W_matrix[0, 0] > 0 and elem.W_matrix[2, 2] > 0
            assert elem.interaction_rate > 0
            assert elem.n_scattering_events == 200
            assert dict(elem.atomic_densities) == {'N': pytest.approx(
                ATOMIC_DENSITY)}

    @pytest.mark.xcother
    def test_interaction_rate_matches_analytic_formula(self):
        # rate = N_bunch * f_rev * integral(n ds) * sigma, and for a flat
        # profile the integral over the whole ring is n * circumference
        beta0 = self.line.particle_ref.beta0[0]
        expected = BUNCH_INTENSITY*beta0*sc.c*ATOMIC_DENSITY*self.xsec
        total = sum(self.line[nn].interaction_rate
                    for nn in markers(self.line))
        assert np.isclose(total, expected, rtol=1e-9)

    @pytest.mark.xcother
    def test_mean_free_path(self):
        expected = 1.0/(ATOMIC_DENSITY*self.xsec)
        for nn in markers(self.line):
            assert np.isclose(self.line[nn].mean_free_path, expected)

    @pytest.mark.xcother
    def test_partial_configuration_single_element(self):
        nn = markers(self.line)[0]
        rate = self.line[nn].interaction_rate
        configure(self.toy_ring, at=nn,
                  bunch_intensity=2*BUNCH_INTENSITY)
        assert np.isclose(self.line[nn].interaction_rate, 2*rate)

    @pytest.mark.xcother
    def test_partial_configuration_raises_on_wrong_element(self):
        with pytest.raises(ValueError, match='not present'):
            configure(self.toy_ring, at='not_in_the_line')
        with pytest.raises(TypeError, match='not a BeamGasMarker'):
            configure(self.toy_ring, at='mqf.1')
        with pytest.raises(TypeError, match='by name'):
            configure(self.toy_ring, at=0)


#############################################################
# Particle generation
#############################################################
class TestGenerateParticles:

    @pytest.fixture(autouse=True)
    def _configure(self, toy_ring):
        self.toy_ring = toy_ring
        self.line = configure(toy_ring, n_scattering_events=500)

    @pytest.mark.xcother
    def test_weights_sum_to_the_interaction_rate(self):
        line = self.line
        for nn, particles in line.xcoll.beamgas.generate().items():
            allocated = particles.particle_id >= 0
            assert np.isclose(particles.weight[allocated].sum(),
                              line[nn].interaction_rate, rtol=1e-12)

    @pytest.mark.xcother
    def test_every_particle_interacts_once(self):
        particles, logs = self.line.xcoll.beamgas.generate(return_log=True)
        for nn, part in particles.items():
            assert len(logs[nn].particle_id) == int(
                np.sum(part.particle_id >= 0))

    @pytest.mark.xcother
    def test_generated_distribution_matches_the_optics(self, toy_ring):
        # With Coulomb scattering delta is untouched, so the generated
        # longitudinal distribution must be the matched one
        line = configure(toy_ring, process='coulomb',
                         coulomb_theta=(1e-5, 1e-3),
                         n_scattering_events=20_000)
        nn = markers(line)[0]
        particles = line.xcoll.beamgas.generate(at=nn)
        allocated = particles.particle_id >= 0
        elem = line[nn]

        assert np.isclose(particles.delta[allocated].std(), SIGMA_DELTA,
                          rtol=0.05)
        assert np.isclose(particles.zeta[allocated].std(), SIGMA_Z, rtol=0.05)
        W = elem.W_matrix
        sigma_x = np.sqrt(elem.gemitt_x*(W[0, 0]**2 + W[0, 1]**2)
                          + elem.gemitt_y*(W[0, 2]**2 + W[0, 3]**2)
                          + (elem.dx*SIGMA_DELTA)**2)
        assert np.isclose(particles.x[allocated].std(), sigma_x, rtol=0.05)
        assert np.isclose(particles.x[allocated].mean(), elem.x_co,
                          atol=0.1*sigma_x)

    @pytest.mark.xcother
    def test_particles_start_at_the_element(self):
        line = self.line
        tab = line.get_table()
        for nn, particles in line.xcoll.beamgas.generate().items():
            allocated = particles.particle_id >= 0
            assert np.allclose(particles.s[allocated], tab['s', nn])
            assert np.all(particles.at_element[allocated]
                          == line.element_names.index(nn))

    @pytest.mark.xcother
    def test_raises_if_not_configured(self):
        line = xt.Line(elements=[xc.BeamGasMarker()], element_names=['bg'])
        line.set_particle_ref('electron', p0c=P0C)
        with pytest.raises(ValueError, match='not configured'):
            line.xcoll.beamgas.generate()


#############################################################
# Running the simulation
#############################################################
class TestRun:

    @pytest.fixture(autouse=True)
    def _configure(self, toy_ring):
        self.toy_ring = toy_ring
        self.line = configure(toy_ring, process='coulomb',
                              coulomb_theta=(8e-3, 20e-3),
                              n_scattering_events=200)
        self.bg = self.line.xcoll.beamgas

    def run(self, **kwargs):
        with warnings.catch_warnings():
            # This window truncates the losses on purpose: see
            # test_warns_when_the_window_truncates_the_losses
            warnings.simplefilter('ignore')
            return self.bg.run(**kwargs)

    @pytest.mark.xcother
    def test_analyse_without_tracking(self):
        result = self.bg.analyse()
        assert result.tracked is False
        assert result.rate_tracking is None
        assert result.particles is None
        assert result.rate_scattering > 0
        assert np.isclose(result.lifetime_scattering,
                          BUNCH_INTENSITY/result.rate_scattering)

    @pytest.mark.xcother
    def test_run_with_tracking(self):
        result = self.run(n_turns=20, keep_particles=True)
        assert result.tracked is True
        assert 0 < result.rate_tracking <= result.rate_scattering
        assert np.isclose(result.lifetime_tracking,
                          BUNCH_INTENSITY/result.rate_tracking)
        assert result.particles is not None
        assert result.lost_particles is not None
        assert np.all(result.lost_particles.state <= 0)
        assert np.all(result.lost_particles.particle_id >= 0)
        assert np.isclose(result.lost_particles.weight.sum(),
                          result.rate_tracking)

    @pytest.mark.xcother
    def test_lifetime_is_independent_of_bunch_intensity(self, toy_ring):
        kwargs = dict(process='coulomb', coulomb_theta=(8e-3, 20e-3),
                      n_scattering_events=200, seed=7)
        configure(toy_ring, **kwargs)
        a = self.run(n_turns=20)
        configure(toy_ring, bunch_intensity=10*BUNCH_INTENSITY, **kwargs)
        b = self.run(n_turns=20)
        assert np.isclose(a.rate_tracking*10, b.rate_tracking)
        assert np.isclose(a.lifetime_tracking, b.lifetime_tracking)

    @pytest.mark.xcother
    def test_local_rates_columns(self):
        result = self.run(n_turns=5, keep_particles=True)
        table = result.local_rates
        for col in ('name', 's', 'ds', 'mean_free_path', 'local_rate',
                    'interaction_rate', 'num_particles', 'sum_weight',
                    'num_lost_particles', 'sum_lost_weight'):
            assert col in table._col_names
        # The event weights are normalised to the configured cross section,
        # so this agrees up to the Monte Carlo noise of the importance
        # sampling alone
        assert np.isclose(table.sum_weight.sum(), result.rate_scattering,
                          rtol=0.01)
        assert np.isclose(table.sum_lost_weight.sum(), result.rate_tracking)

    @pytest.mark.xcother
    def test_interaction_log(self):
        result = self.run(n_turns=5, keep_particles=True)
        log = result.interaction_log
        assert set(np.unique(log.gas)) == {'N'}
        assert np.all(log.theta >= 8e-3) and np.all(log.theta <= 20e-3)
        assert np.all(np.isnan(log.photon_energy))  # Coulomb: no photon
        assert np.isclose(log.weight.sum(), result.rate_scattering, rtol=0.01)

    @pytest.mark.xcother
    def test_reproducible_with_seed(self, toy_ring):
        kwargs = dict(process='coulomb', coulomb_theta=(8e-3, 20e-3),
                      n_scattering_events=200)
        rates = []
        for seed in (11, 11, 12):
            configure(toy_ring, seed=seed, **kwargs)
            rates.append(self.run(n_turns=10).rate_tracking)
        assert rates[0] == rates[1]
        assert rates[0] != rates[2]

    @pytest.mark.xcother
    def test_statistical_error(self):
        result = self.run(n_turns=20)
        assert result.rate_tracking_error > 0
        assert result.rate_tracking_error < result.rate_tracking
        assert np.isclose(
            result.lifetime_tracking_error/result.lifetime_tracking,
            result.rate_tracking_error/result.rate_tracking)
        assert self.bg.analyse().rate_tracking_error is None

    @pytest.mark.xcother
    def test_cutoff_scan(self):
        result = self.run(n_turns=20, keep_particles=True)
        scan = result.cutoff_scan
        assert np.isclose(scan.cut[0], 8e-3)
        assert np.all(np.diff(scan.cut) > 0)
        # The first row is the simulation itself: no collimators, so every
        # lost particle is a generated primary
        assert np.isclose(scan.rate_tracking[0], result.rate_tracking)
        assert np.isclose(scan.rate_tracking_error[0],
                          result.rate_tracking_error)
        assert scan.num_events.sum() == len(result.interaction_log.theta)
        assert scan.num_lost.sum() == len(result.lost_particles.state)
        # Raising the cut can only remove losses
        assert np.all(np.diff(scan.rate_tracking) <= 0)
        assert np.all(np.diff(scan.lifetime_tracking) >= 0)
        assert np.all((scan.loss_probability[scan.num_events > 0] >= 0)
                      & (scan.loss_probability[scan.num_events > 0] <= 1))
        # The rate above a cut is the lost weight generated above it
        lost_ids = set()
        log = result.interaction_log
        for nn, pp in result.particles_by_element.items():
            ids = pp.particle_id[(pp.particle_id >= 0) & (pp.state <= 0)]
            lost_ids |= {(nn, ii) for ii in ids}
        lost = np.array([(nn, ii) in lost_ids
                         for nn, ii in zip(log.name, log.particle_id)])
        for ii in (0, len(scan.cut)//2, len(scan.cut) - 1):
            above = log.theta >= scan.cut[ii]
            assert np.isclose(scan.rate_tracking[ii],
                              log.weight[above & lost].sum())

    @pytest.mark.xcother
    def test_warns_when_the_window_truncates_the_losses(self):
        # The toy ring loses particles well below 8 mrad and virtually all
        # of them above 20 mrad, so both cuts of this window bias the result
        with pytest.warns(UserWarning) as record:
            result = self.bg.run(n_turns=20)
        messages = [str(ww.message) for ww in record]
        assert any('lower cut `coulomb_theta[0]`' in mm for mm in messages)
        assert any('above `coulomb_theta[1]`' in mm for mm in messages)
        assert result.rate_above_theta_max > 0.01*result.rate_tracking

    @pytest.mark.xcother
    def test_no_truncation_warning_for_a_wide_window(self, toy_ring):
        configure(toy_ring, process='coulomb', coulomb_theta=(1e-7, 1.0),
                  n_scattering_events=200)
        with warnings.catch_warnings():
            warnings.filterwarnings('error', message='.*coulomb_theta.*')
            result = self.bg.run(n_turns=20)
        assert result.rate_above_theta_max < 1e-3*result.rate_tracking

    @pytest.mark.xcother
    def test_brems_cutoff_scan(self, toy_ring):
        configure(toy_ring, n_scattering_events=200)
        result = self.run(n_turns=5)
        assert np.isclose(result.cutoff_scan.cut[0], 1e6)
        assert np.isclose(result.cutoff_scan.rate_tracking[0],
                          result.rate_tracking)
        assert result.rate_above_theta_max is None

    @pytest.mark.xcother
    def test_raises_on_invalid_run_arguments(self):
        with pytest.raises(ValueError, match='n_turns'):
            self.bg.run(n_turns=0)
        with pytest.raises(ValueError, match='n_replicas'):
            self.bg.run(n_turns=1, n_replicas=0)


#############################################################
# The element is passive during tracking
#############################################################
class TestBeamGasMarkerSerialization:
    """A configured BeamGasMarker keeps its whole configuration in JSON."""

    @pytest.mark.parametrize('process', ['bremsstrahlung', 'coulomb'])
    def test_configured_markers_survive_json(self, toy_ring, tmp_path,
                                             process):
        line = configure(toy_ring, process=process)
        names = markers(line)
        for ii, nn in enumerate(names):
            # Distinct non-zero values, else the comparison would be vacuous
            for jj, cc in enumerate(('x_co', 'px_co', 'y_co', 'py_co',
                                     'zeta_co', 'delta_co')):
                setattr(line[nn], cc, 1e-6 * (ii + 1) * (jj + 1))
            line[nn].seed = 1997 + ii
            line[nn].atomic_densities = {'N': ATOMIC_DENSITY * (ii + 1),
                                         'H': 1e12 * (ii + 1)}

        line.to_json(tmp_path / 'line.json')
        loaded = xt.load(tmp_path / 'line.json')

        for nn in names:
            marker = loaded[nn]
            assert isinstance(marker, xc.BeamGasMarker)
            assert line[nn].W_matrix[0, 0] > 0 and line[nn].interaction_rate > 0
            for field in xc.BeamGasMarker._xofields:
                np.testing.assert_array_equal(
                    getattr(marker, field), getattr(line[nn], field),
                    err_msg=f'{nn}: {field} changed in the JSON round trip')
            assert marker.process == process
            assert marker.atomic_densities == line[nn].atomic_densities


class TestPassiveTracking:

    @pytest.mark.xcother
    def test_tracking_is_not_affected(self, toy_ring):
        line = toy_ring['line']
        particles = line.build_particles(x=[1e-4, 2e-4], px=[1e-6, -1e-6])
        reference = particles.copy()
        line.track(particles, num_turns=5)

        line_no_beamgas = line.copy()
        line_no_beamgas.discard_tracker()
        for nn in [nn for nn in line_no_beamgas.element_names
                   if isinstance(line_no_beamgas[nn], xc.BeamGasMarker)]:
            line_no_beamgas.element_dict[nn] = xt.Marker()
        line_no_beamgas.build_tracker()
        line_no_beamgas.track(reference, num_turns=5)

        assert np.allclose(particles.x, reference.x, rtol=0, atol=1e-15)
        assert np.allclose(particles.px, reference.px, rtol=0, atol=1e-15)

    @pytest.mark.xcother
    def test_element_is_not_collective(self, toy_ring):
        assert not toy_ring['line']['BeamGasMarker.0'].iscollective


# =============================
# == Test BeamGas generator ===
# =============================

def _ring():
    """Four-cell electron ring of the beam-gas example, without markers."""
    env = xt.Environment()
    line = env.new_line(components=[
        env.new('mqf.1', xt.Quadrupole, length=0.3, k1=0.1),
        env.new('d1.1', xt.Drift, length=1),
        env.new('mb1.1', xt.Bend, length=3, angle=np.pi/2),
        env.new('d2.1', xt.Drift, length=1),
        env.new('mqd.1', xt.Quadrupole, length=0.3, k1=-0.7),
        env.new('d3.1', xt.Drift, length=1),
        env.new('mb2.1', xt.Bend, length=3, angle=np.pi/2),
        env.new('d4.1', xt.Drift, length=1),
        env.new('mqf.2', xt.Quadrupole, length=0.3, k1=0.1),
        env.new('d1.2', xt.Drift, length=1),
        env.new('mb1.2', xt.Bend, length=3, angle=np.pi/2),
        env.new('d2.2', xt.Drift, length=1),
        env.new('mqd.2', xt.Quadrupole, length=0.3, k1=-0.7),
        env.new('d3.2', xt.Drift, length=1),
        env.new('mb2.2', xt.Bend, length=3, angle=np.pi/2),
        env.new('d4.2', xt.Drift, length=1),
    ])
    line.set_particle_ref('electron', p0c=1e9)
    line.configure_bend_model(core='full', edge=None)
    return line


BEAM = dict(nemitt_x=1e-5, nemitt_y=1e-7, sigma_z=4e-3, sigma_delta=1e-3,
            bunch_intensity=4e9)
DENSITY_N = 2 * 1e-7 * 1e2 / (sc.Boltzmann * 293.15)  # N2 at 1e-7 mbar


def _ring_with_markers():
    """The ring with eight equally spaced markers, ring closed."""
    line = _ring()
    length = line.get_length()
    line.xcoll.beamgas.install_markers(at=list(np.arange(1, 8) * length / 8))
    return line


def _gas(line):
    """A uniform N profile and a linearly increasing H one."""
    s = np.linspace(0, line.get_length(), 5)
    return xt.Table({
        'name': np.array([f'p{ii}' for ii in range(len(s))]),
        's': s,
        'N': np.full(len(s), DENSITY_N),
        'H': 1e13 * (1 + s),
    })


@pytest.fixture(scope='module')
def ring():
    """
    The ring with markers and its 4d twiss. Building a tracker compiles its
    kernels, for each new line: the other tests configure fresh rings with
    the same layout using this twiss, and track in this line.
    """
    line = _ring_with_markers()
    return line, line.twiss(method='4d')


def _configure(line, **kwargs):
    config = dict(gas_density=_gas(line), process='bremsstrahlung',
                  bremsstrahlung_energy_cut=1e6, n_scattering_events=200, seed=1997,
                  method='4d', verbose=False, **BEAM)
    config.update(kwargs)
    line.xcoll.beamgas.configure(**config)


def _place_markers(line, positions):
    """Install markers by hand, as in the examples: env.place + insert."""
    env = line.env
    places = []
    for ii, at in enumerate(positions):
        env.elements[f'bg.{ii}'] = xc.BeamGasMarker()
        places.append(env.place(f'bg.{ii}', at=at))
    line.insert(places)
    return [f'bg.{ii}' for ii in range(len(positions))]


def test_facade_returns_a_generator_bound_to_the_line():
    line = _ring()
    bg = line.xcoll.beamgas
    assert isinstance(bg, xc.BeamGasGenerator)
    assert bg.line is line


def test_generator_needs_a_line():
    with pytest.raises(TypeError, match='xtrack.Line'):
        xc.BeamGasGenerator(None)


def test_marker_names_are_in_line_order():
    line = _ring()
    assert line.xcoll.beamgas.marker_names == []

    length = line.get_length()
    names = _place_markers(line, [length, 3.0, 0.5 * length])
    assert line.xcoll.beamgas.marker_names == [names[1], names[2], names[0]]


def test_repeated_marker_is_refused():
    line = _ring()
    env = line.env
    env.elements['bg'] = xc.BeamGasMarker()
    line.insert([env.place('bg', at=1.0), env.place('bg', at=2.0)])
    with pytest.raises(ValueError, match='more than once'):
        line.xcoll.beamgas.marker_names


# The same positions given to env.place directly and to install_markers
POSITIONS = {
    'number':         lambda env: dict(at=3.0),
    'element':        lambda env: dict(at='mb1.1'),
    'start':          lambda env: dict(at='mqf.2@start'),
    'end':            lambda env: dict(at='mqd.1@end'),
    'from':           lambda env: dict(at=0.5, from_='mb2.1'),
    'from_anchor':    lambda env: dict(at=-0.1, from_='mb2.1',
                                       from_anchor='end'),
    'from_at_anchor': lambda env: dict(at=0.2, from_='mb1.2@start'),
    'expression':     lambda env: dict(at='2 * s_bg'),
    'reference':      lambda env: dict(at=3 * env.ref['s_bg']),
}


@pytest.mark.parametrize('position', POSITIONS.values(), ids=POSITIONS.keys())
def test_install_markers_places_like_env_place(position):
    manual = _ring()
    env = manual.env
    env['s_bg'] = 2.6
    env.elements['bg'] = xc.BeamGasMarker()
    manual.insert([env.place('bg', **position(env))])

    line = _ring()
    line.env['s_bg'] = 2.6
    names = line.xcoll.beamgas.install_markers(
        close_ring=False, **position(line.env))

    assert names == ['beamgas.0']
    assert isinstance(line['beamgas.0'], xc.BeamGasMarker)
    tab, tab_manual = line.get_table(), manual.get_table()
    assert tab['s', 'beamgas.0'] == tab_manual['s', 'bg']
    # The rest of the line is cut in the same way
    np.testing.assert_array_equal(tab.s, tab_manual.s)
    np.testing.assert_array_equal(tab.element_type, tab_manual.element_type)


def test_install_markers_closes_the_ring():
    line = _ring()
    bg = line.xcoll.beamgas

    names = bg.install_markers(at=[1.0, 5.0])
    assert names == ['beamgas.0', 'beamgas.1', 'beamgas.2']
    assert bg.marker_names == names
    assert line.get_table()['s', 'beamgas.2'] == line.get_length()

    # The ring is already closed: no other marker at the end
    assert bg.install_markers(at=8.0) == ['beamgas.3']
    assert bg.marker_names[-1] == 'beamgas.2'


def test_install_markers_with_a_marker_at_the_end():
    line = _ring()
    names = line.xcoll.beamgas.install_markers(at=[1.0, line.get_length()])
    assert names == ['beamgas.0', 'beamgas.1']


def test_install_markers_without_closing_the_ring():
    line = _ring()
    names = line.xcoll.beamgas.install_markers(
        at=[1.0, 5.0], close_ring=False)
    assert names == ['beamgas.0', 'beamgas.1']
    assert line.get_table()['s', 'beamgas.1'] < line.get_length()


def test_install_markers_names():
    line = _ring()
    bg = line.xcoll.beamgas
    line.env.elements['beamgas.1'] = xt.Marker()

    assert bg.install_markers(
        at=[1.0, 2.0], close_ring=False) == ['beamgas.0', 'beamgas.2']
    assert bg.install_markers(
        at=3.0, names='my_bg', close_ring=False) == ['my_bg']
    assert bg.install_markers(
        at=4.0, prefix='bg', close_ring=False) == ['bg.0']
    with pytest.raises(ValueError, match='already used'):
        bg.install_markers(at=5.0, names='my_bg')
    with pytest.raises(ValueError, match='repeated'):
        bg.install_markers(at=[5.0, 6.0], names=['a', 'a'])


def test_install_markers_checks_its_arguments():
    line = _ring()
    bg = line.xcoll.beamgas
    with pytest.raises(ValueError, match='`from_` has 1 entries'):
        bg.install_markers(at=[1.0, 2.0], from_=['mb1.1'])
    with pytest.raises(ValueError, match='`names` has 1 entries'):
        bg.install_markers(at=[1.0, 2.0], names=['a'])
    with pytest.raises(ValueError, match='at least one'):
        bg.install_markers(at=[])
    assert bg.marker_names == []


@pytest.mark.parametrize('process', ['bremsstrahlung', 'coulomb'])
def test_configure_stores_the_configuration_on_the_markers(ring, process):
    _, tw = ring
    line = _ring_with_markers()
    gas = _gas(line)
    _configure(line, twiss=tw, gas_density=gas, process=process,
               coulomb_theta=(1e-6, 0.3))
    bg = line.xcoll.beamgas
    names = bg.marker_names

    ref = line.particle_ref
    p0c = ref.p0c[0]
    if process == 'bremsstrahlung':
        xsec = {Z: BremsstrahlungCalculator(Z, p0c, energy_cut=1e6)
                .compute_xsec() for Z in (7, 1)}
    else:
        xsec = {Z: CoulombScatteringCalculator(Z, p0c, q0=-1,
                                               theta_lim=(1e-6, 0.3))
                .compute_xsec() for Z in (7, 1)}
    f_rev = ref.beta0[0] * sc.c / line.get_length()
    tab = line.get_table()

    s_before = 0.0
    for nn in names:
        marker = line[nn]
        s = tab['s', nn]
        assert marker.process == process
        assert marker.p0c == p0c
        assert marker.ds == pytest.approx(s - s_before)
        np.testing.assert_allclose(marker.W_matrix, tw['W_matrix', nn][:4, :4],
                                   rtol=1e-12, atol=1e-15)
        for name, col in [('dx', 'dx'), ('x_co', 'x'), ('delta_co', 'delta')]:
            assert getattr(marker, name) == pytest.approx(
                tw[col, nn], rel=1e-12, abs=1e-15)
        densities = marker.atomic_densities
        assert densities['N'] == pytest.approx(DENSITY_N)
        assert densities['H'] == pytest.approx(1e13 * (1 + s))
        assert marker.mean_free_path == pytest.approx(
            1 / (densities['N'] * xsec[7] + densities['H'] * xsec[1]))
        # The profiles are linear: the integrals over the section are exact
        integral_n = DENSITY_N * (s - s_before)
        integral_h = 1e13 * ((s - s_before) + (s**2 - s_before**2) / 2)
        assert marker.interaction_rate == pytest.approx(
            BEAM['bunch_intensity'] * f_rev
            * (integral_n * xsec[7] + integral_h * xsec[1]), rel=1e-10)
        assert marker.bunch_intensity == BEAM['bunch_intensity']
        assert marker.n_scattering_events == 200
        assert marker.seed == 1997
        if process == 'bremsstrahlung':
            assert marker.bremsstrahlung_energy_cut == 1e6
            assert marker.rate_above_theta_max == 0
        else:
            assert (marker.coulomb_theta_min, marker.coulomb_theta_max) == (
                1e-6, 0.3)
            assert marker.rate_above_theta_max > 0
        s_before = s


def test_configure_does_not_modify_the_gas_density(ring):
    line = _ring_with_markers()
    gas = _gas(line)
    h_before = gas.H.copy()
    _configure(line, twiss=ring[1], gas_density=gas)
    np.testing.assert_array_equal(gas.H, h_before)


def test_configure_stores_a_drawn_seed(ring):
    line = _ring_with_markers()
    _configure(line, twiss=ring[1], seed=None)
    seeds = {line[nn].seed for nn in line.xcoll.beamgas.marker_names}
    assert len(seeds) == 1
    assert seeds.pop() > 0

    with pytest.raises(ValueError, match='non-negative'):
        _configure(line, twiss=ring[1], seed=-1)
    with pytest.raises(TypeError, match='integer'):
        _configure(line, twiss=ring[1], seed=1.5)


def test_configure_a_subset_of_the_markers(ring):
    line, tw = _ring_with_markers(), ring[1]
    _configure(line, twiss=tw)
    names = line.xcoll.beamgas.marker_names
    rates = {nn: line[nn].interaction_rate for nn in names}

    # One section integrated on its own gives the same rate
    for nn in names:
        line[nn].interaction_rate = 0
        _configure(line, twiss=tw, at=nn)
        assert line[nn].interaction_rate == pytest.approx(rates[nn],
                                                          rel=1e-12)

    # Only the selected markers are configured: the rate goes as N
    _configure(line, twiss=tw, at=names[2:4],
               bunch_intensity=2 * BEAM['bunch_intensity'])
    for nn in names:
        factor = 2 if nn in names[2:4] else 1
        assert line[nn].interaction_rate == pytest.approx(
            factor * rates[nn], rel=1e-12)


def test_configure_computes_the_twiss(ring):
    line, tw = ring
    _configure(line)
    computed = {nn: line[nn].to_dict()
                for nn in line.xcoll.beamgas.marker_names}
    _configure(line, twiss=tw)
    for nn, dct in computed.items():
        assert line[nn].to_dict().keys() == dct.keys()
        for kk, vv in dct.items():
            np.testing.assert_array_equal(line[nn].to_dict()[kk], vv)


def test_configure_requires_the_last_marker_at_the_end_of_the_line():
    line = _ring()
    line.xcoll.beamgas.install_markers(at=[1.0, 5.0], close_ring=False)
    with pytest.raises(ValueError, match='must sit at the end of the line'):
        _configure(line)


def test_configure_checks_its_arguments(ring):
    line = ring[0]
    with pytest.raises(ValueError, match='`sigma_z` is required'):
        _configure(line, sigma_z=None)
    with pytest.raises(ValueError, match='not both'):
        _configure(line, gemitt_x=1e-9, gemitt_y=1e-11)
    with pytest.raises(TypeError, match=r'xt\.Table'):
        _configure(line, gas_density={'s': [0.0]})
    with pytest.raises(ValueError, match='process'):
        _configure(line, process='other')
    with pytest.raises(ValueError, match="'mb1.1' is not present"):
        _configure(line, at='mb1.1')
    with pytest.raises(TypeError, match='not a BeamGasMarker'):
        _configure(line, at='mqf.1')
    for at in (42, [42]):
        with pytest.raises(TypeError, match='selected by name'):
            _configure(line, at=at)

    protons = _ring_with_markers()
    protons.set_particle_ref('proton', p0c=1e9)
    with pytest.raises(ValueError, match='electron and positron'):
        _configure(protons, twiss=ring[1])

    no_markers = _ring()
    with pytest.raises(ValueError, match='install_markers'):
        _configure(no_markers)


COORDINATES = ('x', 'px', 'y', 'py', 'zeta', 'delta', 'weight', 's',
               'at_element', 'particle_id')


def _assert_same_particles(part, other):
    alive, alive_other = part.state > 0, other.state > 0
    assert np.sum(alive) == np.sum(alive_other) > 0
    for nn in COORDINATES:
        np.testing.assert_array_equal(
            getattr(part, nn)[alive], getattr(other, nn)[alive_other],
            err_msg=f'{nn} differs')


def test_generate_at_one_or_several_markers(ring):
    line = _ring_with_markers()
    _configure(line, twiss=ring[1])
    bg = line.xcoll.beamgas
    names = bg.marker_names

    assert isinstance(bg.generate(at=names[1]), xt.Particles)
    assert list(bg.generate(at=[names[3], names[1]])) == [names[1], names[3]]
    particles, logs = bg.generate(return_log=True)
    assert list(particles) == list(logs) == names
    part, log = bg.generate(at=names[1], return_log=True)
    assert isinstance(log, xt.Table)
    assert line[names[1]].scatter_log is not None


@pytest.mark.parametrize('process', ['bremsstrahlung', 'coulomb'])
def test_generated_particles(ring, process):
    line = _ring_with_markers()
    _configure(line, twiss=ring[1], process=process,
               coulomb_theta=(1e-6, 0.3))
    bg = line.xcoll.beamgas
    ref = line.particle_ref

    tab = line.get_table()
    for nn in bg.marker_names:
        part, log = bg.generate(at=nn, return_log=True)
        alive = part.state > 0
        assert np.sum(alive) == 200
        assert np.all(part.s[alive] == tab['s', nn])
        assert np.all(part.at_element[alive]
                      == line.element_names.index(nn))
        assert part.q0 == ref.q0 and part.mass0 == ref.mass0
        assert np.all(part.pdg_id[alive] == ref.pdg_id[0])
        # The weights carry the interaction rate of the section: exactly for
        # bremsstrahlung, on average for the importance-sampled Coulomb angles
        if process == 'bremsstrahlung':
            assert np.sum(part.weight[alive]) == pytest.approx(
                line[nn].interaction_rate, rel=1e-12)
        # One interaction per particle, on the gas species of the profile
        np.testing.assert_array_equal(np.sort(log.particle_id),
                                      np.sort(part.particle_id[alive]))
        assert set(log.gas) <= {'N', 'H'}
        assert np.all(log.name == nn)
        if process == 'coulomb':
            assert np.all((log.theta >= 1e-6) & (log.theta <= 0.3))
        else:
            assert np.all(log.photon_energy >= 1e6)


def test_beam_without_coupling_is_the_twiss_construction(ring):
    # Without coupling, the beam built from W_matrix is the classic one from
    # the Twiss parameters, sample by sample
    _, tw = ring
    line = _ring_with_markers()
    _configure(line, twiss=tw)
    for nn in line.xcoll.beamgas.marker_names:
        marker = line.element_dict[nn]
        x, px, y, py, _, delta = marker._generate_primaries(
            1000, np.random.default_rng(42))
        u = np.random.default_rng(42).standard_normal((6, 1000))
        ex, ey = marker.gemitt_x, marker.gemitt_y
        bx, ax, by, ay = (tw[kk, nn] for kk in ('betx', 'alfx', 'bety', 'alfy'))
        assert np.allclose(delta, marker.sigma_delta*u[5] + marker.delta_co)
        d = marker.sigma_delta*u[5]
        np.testing.assert_allclose(
            x, np.sqrt(ex*bx)*u[0] + tw['dx', nn]*d + tw['x', nn], atol=1e-15)
        np.testing.assert_allclose(
            px, np.sqrt(ex/bx)*(u[1] - ax*u[0]) + tw['dpx', nn]*d + tw['px', nn],
            atol=1e-15)
        np.testing.assert_allclose(
            y, np.sqrt(ey*by)*u[2] + tw['dy', nn]*d + tw['y', nn], atol=1e-15)
        np.testing.assert_allclose(
            py, np.sqrt(ey/by)*(u[3] - ay*u[2]) + tw['dpy', nn]*d + tw['py', nn],
            atol=1e-15)


def _coupled_ring_with_markers():
    """The ring with a skew quadrupole, coupling x and y, and the markers."""
    line = _ring()
    line.env.new('mqs', xt.Quadrupole, length=0.1, k1s=0.3)
    line.insert('mqs', at=1.0)
    length = line.get_length()
    line.xcoll.beamgas.install_markers(at=list(np.arange(1, 8) * length / 8))
    return line


def test_beam_with_coupling_is_matched():
    # With coupling, the generated beam has the covariance of the coupled
    # normal modes, W diag(eps) W^T, plus the dispersive part; the x-py and
    # y-px correlations missed by a Twiss construction are present
    line = _coupled_ring_with_markers()
    tw = line.twiss(method='4d')
    _configure(line, twiss=tw)
    n = 40_000
    for nn in line.xcoll.beamgas.marker_names:
        marker = line.element_dict[nn]
        W = marker.W_matrix
        assert np.abs(W[0, 2]) + np.abs(W[2, 0]) > 0.05*np.abs(W[0, 0])
        x, px, y, py, _, _ = marker._generate_primaries(
            n, np.random.default_rng(7))
        sample = np.cov(np.array([x, px, y, py]))
        emitt = np.diag([marker.gemitt_x, marker.gemitt_x,
                         marker.gemitt_y, marker.gemitt_y])
        disp = np.array([marker.dx, marker.dpx, marker.dy, marker.dpy])
        expected = W @ emitt @ W.T + marker.sigma_delta**2*np.outer(disp, disp)
        sigma = np.sqrt(np.diag(expected))
        # Correlation matrices agree within the statistical error (~1/sqrt(n))
        np.testing.assert_allclose(sample/np.outer(sigma, sigma),
                                   expected/np.outer(sigma, sigma), atol=0.03)


def test_generation_does_not_depend_on_the_other_markers(ring):
    line = _ring_with_markers()
    _configure(line, twiss=ring[1])
    bg = line.xcoll.beamgas
    names = bg.marker_names

    single_job = bg.generate()
    for nn in reversed(names):
        _assert_same_particles(bg.generate(at=nn), single_job[nn])
    for nn, part in bg.generate(at=names[::-2]).items():
        _assert_same_particles(part, single_job[nn])


def test_replicas(ring):
    line = _ring_with_markers()
    _configure(line, twiss=ring[1])
    bg = line.xcoll.beamgas
    nn = bg.marker_names[2]

    one = bg.generate(at=nn)
    first = bg.generate(at=nn, replica=0, n_replicas=3)
    replicas = [first] + [bg.generate(at=nn, replica=rr, n_replicas=3)
                          for rr in (1, 2)]

    # The same stream, weights divided by the number of replicas
    alive = one.state > 0
    np.testing.assert_array_equal(first.x[first.state > 0], one.x[alive])
    np.testing.assert_array_equal(
        first.weight[first.state > 0], one.weight[alive] * (1 / 3))
    # Independent samples, which together carry the rate once
    assert not np.array_equal(replicas[1].x[:10], replicas[2].x[:10])
    total = sum(np.sum(pp.weight[pp.state > 0]) for pp in replicas)
    assert total == pytest.approx(line[nn].interaction_rate, rel=1e-12)


@pytest.mark.parametrize('process', ['bremsstrahlung', 'coulomb'])
def test_generation_from_a_reloaded_line(ring, tmp_path, process):
    line = _ring_with_markers()
    _configure(line, twiss=ring[1], process=process)
    names = line.xcoll.beamgas.marker_names
    expected = line.xcoll.beamgas.generate(at=names[1:4])

    line.to_json(tmp_path / 'line.json')
    line.env['ring'] = line
    line.env.to_json(tmp_path / 'env.json')
    for loaded in (xt.load(tmp_path / 'line.json'),
                   xt.load(tmp_path / 'env.json').lines['ring']):
        reloaded = loaded.xcoll.beamgas.generate(at=names[1:4])
        for nn, part in expected.items():
            _assert_same_particles(reloaded[nn], part)


def test_generate_checks_its_arguments(ring):
    line = _ring_with_markers()
    bg = line.xcoll.beamgas
    nn = bg.marker_names[1]
    with pytest.raises(ValueError, match='not configured'):
        bg.generate(at=nn)

    _configure(line, twiss=ring[1])
    with pytest.raises(ValueError, match='replica'):
        bg.generate(at=nn, replica=2, n_replicas=2)
    with pytest.raises(ValueError, match='n_replicas'):
        bg.generate(at=nn, n_replicas=0)

    line[nn].atomic_densities = {'N': 0.0}
    with pytest.raises(ValueError, match='gas densities are zero'):
        bg.generate(at=nn)

    line.set_particle_ref('electron', p0c=2e9)
    with pytest.raises(ValueError, match='configure the markers again'):
        bg.generate(at=nn)


def _fake_track(part, seed):
    """
    Stand-in for tracking: half of the particles are lost, on an aperture
    (state 0) or in a collimator (LOST_ON_MATERIAL = -330), and the first
    lost one produces a lost secondary, which carries its weight.
    """
    rng = np.random.default_rng(seed)
    alive = np.flatnonzero(part.state > 0)
    lost = alive[rng.random(len(alive)) < 0.5]
    part.state[lost] = rng.choice([0, -330], size=len(lost))
    part.at_turn[alive] = 10

    free = np.flatnonzero(part.particle_id < 0)[0]
    with part._bypass_linked_vars():
        for _, nn in xt.Particles.per_particle_vars:
            getattr(part, nn)[free] = getattr(part, nn)[lost[0]]
    part.particle_id[free] = np.max(part.particle_id) + 1
    part.parent_particle_id[free] = part.particle_id[lost[0]]


def _lost_contributions(part):
    primary = (part.parent_particle_id == part.particle_id) & (
        part.particle_id >= 0)
    lost = (part.state <= 0) & primary
    return part.weight[primary] * lost[primary]


def test_analyse_without_particles(ring):
    line = _ring_with_markers()
    _configure(line, twiss=ring[1], process='coulomb',
               coulomb_theta=(1e-6, 0.3))
    bg = line.xcoll.beamgas
    result = bg.analyse()

    names = bg.marker_names
    rates = [line[nn].interaction_rate for nn in names]
    assert result.element_names == names
    assert result.rate_scattering == pytest.approx(np.sum(rates), rel=1e-12)
    assert result.lifetime_scattering == pytest.approx(
        BEAM['bunch_intensity'] / np.sum(rates), rel=1e-12)
    assert result.rate_above_theta_max == pytest.approx(
        sum(line[nn].rate_above_theta_max for nn in names), rel=1e-12)
    assert result.tracked is False
    assert result.rate_tracking is None and result.rate_generated is None
    assert set(result.local_rates._col_names) == {
        'name', 's', 'ds', 'mean_free_path', 'local_rate',
        'interaction_rate'}

    _configure(line, twiss=ring[1])
    assert bg.analyse().rate_above_theta_max is None


def test_analyse_merged_particles_and_samples_by_marker(ring):
    line = _ring_with_markers()
    _configure(line, twiss=ring[1])
    bg = line.xcoll.beamgas
    samples = bg.generate()

    untracked = bg.analyse(xt.Particles.merge(list(samples.values())))
    assert untracked.tracked is False
    assert untracked.rate_tracking is None
    assert untracked.rate_generated == pytest.approx(
        untracked.rate_scattering, rel=1e-12)

    for ii, part in enumerate(samples.values()):
        _fake_track(part, seed=ii)
    expected = sum(np.sum(_lost_contributions(pp))
                   for pp in samples.values())

    by_marker = bg.analyse(samples)
    merged = bg.analyse(xt.Particles.merge(list(samples.values())[::-1]))
    singles = [bg.analyse(pp, at=nn) for nn, pp in samples.items()]

    for result in (by_marker, merged):
        assert result.tracked is True
        assert result.rate_tracking == pytest.approx(expected, rel=1e-12)
        assert result.lifetime_tracking == pytest.approx(
            BEAM['bunch_intensity'] / expected, rel=1e-12)
    assert sum(rr.rate_tracking for rr in singles) == pytest.approx(
        expected, rel=1e-12)

    # Per-marker counts and errors: from the samples of each marker only
    assert merged.rate_tracking_error is None
    assert 'sum_lost_weight' not in merged.local_rates._col_names
    variance = 0
    for single, nn in zip(singles, samples):
        contribution = _lost_contributions(samples[nn])
        n = len(contribution)
        error = np.sqrt(n * np.var(contribution, ddof=1))
        assert single.rate_tracking_error == pytest.approx(error, rel=1e-9)
        assert by_marker.local_rates['sum_lost_weight_error', nn] == (
            pytest.approx(error, rel=1e-9))
        for col in ('num_particles', 'sum_weight', 'num_lost_particles',
                    'sum_lost_weight'):
            assert single.local_rates[col, nn] == by_marker.local_rates[col, nn]
        variance += error**2
    assert by_marker.rate_tracking_error == pytest.approx(
        np.sqrt(variance), rel=1e-9)


def test_analyse_replicas(ring):
    line = _ring_with_markers()
    _configure(line, twiss=ring[1])
    bg = line.xcoll.beamgas
    n_replicas = 3
    replicas = {nn: [] for nn in bg.marker_names}
    for rr in range(n_replicas):
        for nn, part in bg.generate(replica=rr,
                                    n_replicas=n_replicas).items():
            _fake_track(part, seed=rr)
            replicas[nn].append(part)

    result = bg.analyse(replicas)
    merged = bg.analyse(xt.Particles.merge(
        [pp for vv in replicas.values() for pp in vv]))
    assert result.rate_tracking == pytest.approx(merged.rate_tracking,
                                                 rel=1e-12)
    assert result.rate_generated == pytest.approx(result.rate_scattering,
                                                  rel=1e-12)
    np.testing.assert_array_equal(result.local_rates.n_replicas, n_replicas)
    # Independent samples: their variances add up
    variance = sum(len(cc) * np.var(cc, ddof=1)
                   for vv in replicas.values()
                   for cc in map(_lost_contributions, vv))
    assert result.rate_tracking_error == pytest.approx(np.sqrt(variance),
                                                       rel=1e-9)


@pytest.mark.parametrize('process', ['bremsstrahlung', 'coulomb'])
def test_analyse_with_the_records_of_the_interactions(ring, process):
    line = _ring_with_markers()
    _configure(line, twiss=ring[1], process=process,
               coulomb_theta=(1e-6, 0.3))
    bg = line.xcoll.beamgas
    samples = {nn: [] for nn in bg.marker_names}
    logs = {nn: [] for nn in bg.marker_names}
    for rr in range(2):
        particles, records = bg.generate(replica=rr, n_replicas=2,
                                         return_log=True)
        for nn in particles:
            _fake_track(particles[nn], seed=rr)
            samples[nn].append(particles[nn])
            # Any table-like record works, e.g. one reloaded with pandas
            logs[nn].append(records[nn].to_pandas())

    with warnings.catch_warnings():
        # The fake tracking loses particles at all angles and energies: the
        # generation window looks truncated
        warnings.simplefilter('ignore')
        result = bg.analyse(samples, logs=logs)
    scan = result.cutoff_scan
    log = result.interaction_log
    assert len(log.particle_id) == 2 * 8 * 200
    assert set(log.replica) == {0, 1}
    # The first row of the scan is the whole sample
    assert scan.num_events.sum() == len(log.particle_id)
    assert scan.rate_tracking[0] == pytest.approx(result.rate_tracking,
                                                  rel=1e-12)
    assert scan.rate_tracking_error[0] == pytest.approx(
        result.rate_tracking_error, rel=1e-9)
    if process == 'coulomb':
        assert scan.cut[0] == pytest.approx(1e-6)
        assert result.rate_above_theta_max > 0
    else:
        assert scan.cut[0] == pytest.approx(1e6)
        assert result.rate_above_theta_max is None


def test_analyse_checks_its_arguments(ring):
    line = _ring_with_markers()
    bg = line.xcoll.beamgas
    nn = bg.marker_names[1]
    with pytest.raises(ValueError, match='not configured'):
        bg.analyse()

    _configure(line, twiss=ring[1])
    part, log = bg.generate(at=nn, return_log=True)
    other, other_log = bg.generate(at=nn, replica=1, n_replicas=2,
                                   return_log=True)
    with pytest.raises(ValueError, match='keys select the markers'):
        bg.analyse({nn: part}, at=nn)
    with pytest.raises(TypeError, match='xtrack.Particles'):
        bg.analyse({nn: [part, 'other']})
    with pytest.raises(ValueError, match='No particles'):
        bg.analyse({nn: []})
    with pytest.raises(ValueError, match='marker by marker'):
        bg.analyse(part, logs={nn: log})
    with pytest.raises(ValueError, match='same markers'):
        bg.analyse({nn: part}, logs={bg.marker_names[0]: log})
    with pytest.raises(ValueError, match='records of interactions'):
        bg.analyse({nn: [part, other]}, logs={nn: [log]})
    with pytest.raises(ValueError, match='does not match the particles'):
        bg.analyse({nn: part}, logs={nn: other_log})


def test_run_tracks_each_sample_from_its_marker(ring, monkeypatch):
    line = _ring_with_markers()
    _configure(line, twiss=ring[1])
    bg = line.xcoll.beamgas
    names = bg.marker_names

    calls = []

    def fake_track(particles, **kwargs):
        calls.append(kwargs)
        _fake_track(particles, seed=len(calls))

    monkeypatch.setattr(line, 'track', fake_track)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')  # see the test with the records
        result = bg.run(n_turns=7, at=names[1:4], n_replicas=2,
                        keep_particles=True)

    assert [cc['ele_start'] for cc in calls] == 2 * names[1:4]
    assert all(cc['ele_stop'] == cc['ele_start'] and cc['num_turns'] == 7
               for cc in calls)

    # The explicit steps give the same result
    samples = {nn: [] for nn in names[1:4]}
    for rr in range(2):
        for nn in names[1:4]:
            part = bg.generate(at=nn, replica=rr, n_replicas=2)
            _fake_track(part, seed=3 * rr + names[1:4].index(nn) + 1)
            samples[nn].append(part)
    explicit = bg.analyse(samples)
    assert result.element_names == explicit.element_names
    assert result.rate_tracking == pytest.approx(explicit.rate_tracking,
                                                 rel=1e-12)
    assert result.rate_tracking_error == pytest.approx(
        explicit.rate_tracking_error, rel=1e-12)
    assert result.cutoff_scan is not None
    assert len(result.interaction_log.particle_id) == 2 * 3 * 200

    assert list(result.particles_by_element) == names[1:4]
    assert np.all(result.lost_particles.state <= 0)


def test_run_tracks_the_particles(ring):
    line, tw = ring
    # No apertures in this ring, and tiny angles: nothing is lost
    _configure(line, twiss=tw, process='coulomb', coulomb_theta=(1e-6, 1e-5))
    result = line.xcoll.beamgas.run(n_turns=3, keep_particles=True)

    assert result.tracked is True
    assert result.rate_tracking == 0
    assert result.lifetime_tracking == np.inf
    assert result.lost_particles is None
    particles = result.particles
    assert np.all(particles.at_turn[particles.state > 0] == 3)


def test_run_checks_its_arguments(ring):
    with pytest.raises(ValueError, match='n_turns'):
        ring[0].xcoll.beamgas.run(n_turns=0)
    for n_replicas in (0, 1.5, True):
        with pytest.raises(ValueError, match='n_replicas'):
            ring[0].xcoll.beamgas.run(n_turns=1, n_replicas=n_replicas)


def _assert_same_tracked_particles(part, other):
    """The same particles, in any order (matched by particle_id)."""
    def allocated_by_id(pp):
        index = np.flatnonzero(pp.particle_id >= 0)
        return index[np.argsort(pp.particle_id[index])]

    index, index_other = allocated_by_id(part), allocated_by_id(other)
    assert len(index) == len(index_other) > 0
    for nn in COORDINATES + ('state', 'at_turn', 'parent_particle_id'):
        np.testing.assert_array_equal(
            getattr(part, nn)[index], getattr(other, nn)[index_other],
            err_msg=f'{nn} differs')


def test_jobs_from_a_saved_line_merge_like_a_single_job(ring, tmp_path):
    """
    Independent jobs, each loading the saved line, generating one marker and
    replica, tracking and saving the particles and the record of their
    interactions, give the particles and the result of a single job.
    """
    line = _ring_with_markers()
    _configure(line, twiss=ring[1])
    line.to_json(tmp_path / 'line.json')
    bg = line.xcoll.beamgas
    names = bg.marker_names
    n_replicas = 2

    single_job = {nn: [] for nn in names}
    single_job_logs = {nn: [] for nn in names}
    for rr in range(n_replicas):
        particles, logs = bg.generate(replica=rr, n_replicas=n_replicas,
                                      return_log=True)
        for nn, part in particles.items():
            _fake_track(part, seed=rr)
            single_job[nn].append(part)
            single_job_logs[nn].append(logs[nn])

    # The jobs, in reverse order, exchanging only files
    jobs = [(nn, rr) for rr in range(n_replicas) for nn in names][::-1]
    for job_id, (nn, rr) in enumerate(jobs):
        job_line = xt.load(tmp_path / 'line.json')
        part, log = job_line.xcoll.beamgas.generate(
            at=nn, replica=rr, n_replicas=n_replicas, return_log=True)
        _fake_track(part, seed=rr)
        part.to_json(tmp_path / f'job.{job_id}.json')
        log.to_pandas().to_csv(tmp_path / f'job.{job_id}.csv', index=False)

    jobs_output = {nn: [None] * n_replicas for nn in names}
    jobs_logs = {nn: [None] * n_replicas for nn in names}
    for job_id, (nn, rr) in enumerate(jobs):
        with open(tmp_path / f'job.{job_id}.json') as fid:
            jobs_output[nn][rr] = xt.Particles.from_dict(json.load(fid))
        jobs_logs[nn][rr] = pd.read_csv(tmp_path / f'job.{job_id}.csv',
                                        float_precision='round_trip')

    for nn in names:
        for rr in range(n_replicas):
            _assert_same_tracked_particles(
                jobs_output[nn][rr], single_job[nn][rr])

    with warnings.catch_warnings():
        warnings.simplefilter('ignore')  # see the test with the records
        expected = bg.analyse(single_job, logs=single_job_logs)
        result = bg.analyse(jobs_output, logs=jobs_logs)

    # Same particles, summed in another order (the loaded ones are
    # reorganized): equal to rounding
    assert result.rate_tracking == pytest.approx(
        expected.rate_tracking, rel=1e-12)
    assert result.rate_tracking_error == pytest.approx(
        expected.rate_tracking_error, rel=1e-9)
    for col in ('n_replicas', 'num_particles', 'num_lost_particles'):
        np.testing.assert_array_equal(
            result.local_rates[col], expected.local_rates[col])
    for col in ('sum_weight', 'sum_lost_weight'):
        np.testing.assert_allclose(
            result.local_rates[col], expected.local_rates[col], rtol=1e-12)
    for col in ('num_events', 'num_lost'):
        np.testing.assert_array_equal(
            result.cutoff_scan[col], expected.cutoff_scan[col])
    np.testing.assert_allclose(result.cutoff_scan.rate_tracking,
                               expected.cutoff_scan.rate_tracking, rtol=1e-12)
    for col in ('name', 'replica', 'particle_id', 'gas', 'photon_energy',
                'weight'):
        np.testing.assert_array_equal(
            result.interaction_log[col], expected.interaction_log[col])
    merged = bg.analyse(xt.Particles.merge(
        [pp for vv in jobs_output.values() for pp in vv]))
    assert merged.rate_tracking == pytest.approx(
        expected.rate_tracking, rel=1e-12)
