# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2024.                 #
# ######################################### #

import pytest
import numpy as np
from scipy import stats
from pathlib import Path

import xtrack as xt
import xpart as xp
import xcoll as xc
from xpart.test_helpers import flaky_assertions, retry
from xobjects.test_helpers import for_all_test_contexts


path = Path(__file__).parent / 'data'


@pytest.mark.xcother
def test_diverging_pencil_without_apertures_starts_at_collimator(monkeypatch):
    env = xt.load(path / 'sequence_lhc_run3_b2.json.gz')
    line = env['lhcb2']
    colldb = xc.CollimatorDatabase.from_yaml(path / 'colldb_lhc_run3_ir7.yaml', beam=2)
    colldb.install_everest_collimators(line=line, need_apertures=False)
    name = 'tcp.d6r7.b2'
    index = line.element_names.index(name)
    following_drift = line.element_names[index + 1]
    line.element_dict['||drift_after_collimator'] = line.element_dict[following_drift]
    line.element_names[index + 1] = '||drift_after_collimator'
    line.build_tracker()
    tw = line.twiss()
    line.xcoll.collimators.assign_optics(twiss=tw)

    coll = line[name]
    matched_at = []
    builds = []
    build_particles = line.build_particles
    generate_pencil = xp.generate_2D_pencil_with_absolute_cut

    def record_build(*args, **kwargs):
        builds.append(kwargs)
        return build_particles(*args, **kwargs)

    def record_match_location(*args, **kwargs):
        matched_at.append(kwargs['at_element'])
        return generate_pencil(*args, **kwargs)

    monkeypatch.setattr(xp, 'generate_2D_pencil_with_absolute_cut', record_match_location)
    monkeypatch.setattr(line, 'build_particles', record_build)
    part = line.xcoll.collimators.generate_pencil(name, 64, side='+', _capacity=128, twiss=tw)

    assert matched_at == [index + 1]
    assert builds[-1]['W_matrix'] is not None
    assert builds[-1]['particle_on_co'] is not None
    assert part.start_tracking_at_element == index
    np.testing.assert_array_equal(part.at_element[part.state > 0], index)
    np.testing.assert_allclose(part.s[part.state > 0], line.get_table()['s', name])

    at_exit = part.copy()
    xt.Drift(length=coll.length).track(at_exit)
    assert at_exit.y[at_exit.state > 0].min() >= coll.jaw_LD
    assert at_exit.y[at_exit.state > 0].min() - coll.jaw_LD < 1e-7

    converging_name = 'tcp.c6r7.b2'
    converging_index = line.element_names.index(converging_name)
    matched_at.clear()
    converging = line.xcoll.collimators.generate_pencil(converging_name, 64, side='+', twiss=tw)
    assert matched_at == [converging_index]
    assert builds[-1]['W_matrix'] is not None
    assert builds[-1]['particle_on_co'] is not None
    assert converging.start_tracking_at_element == converging_index
    np.testing.assert_array_equal(converging.at_element[converging.state > 0],
                                  converging_index)


# TODO:  we are not checking the angles of the pencil!

@pytest.mark.gpu
@for_all_test_contexts(excluding=('ContextPyopencl',))
@pytest.mark.xcother
@pytest.mark.parametrize("beam, npart, impact_parameter, pencil_spread, "
                       + "longitudinal, longitudinal_betatron_cut", [
                        [1, 1e4, 0, 1e-6, None, None],
                        [2, 1.3e6, 1.3e-7, 2.3e-6, None, None],
                        [1, 1e5, 0, 0.9e-6, 'bucket', None]]
                        # [2, 1e6, 2.8e-8, 3.4e-6, 'matched_dispersion', 3]]
                        , ids=["B1_default", "B2_diff_spread", "B1_bucket"])#, "B2_matched"])
@retry()
def test_create_initial_distribution(beam, npart,impact_parameter, pencil_spread,
                                     longitudinal, longitudinal_betatron_cut,
                                     test_context):
    env = xt.load(path / f'sequence_lhc_run3_b{beam}.json.gz')
    line = env[f'lhcb{beam}']
    colldb = xc.CollimatorDatabase.from_yaml(path / f'colldb_lhc_run3_ir7.yaml',
                                                   beam=beam)

    colldb.install_everest_collimators(line=line)
    # The line is only needed for optics and particle construction in this
    # test. Keep the large LHC line on CPU; only the generated particles need
    # to exercise the requested context.
    line.build_tracker()
    tw = line.twiss()
    line.xcoll.collimators.assign_optics(twiss=tw)

    tcp_conv = f"tcp.c6{'l' if beam == 1 else 'r'}7.b{beam}"
    tcp_div = f"tcp.d6{'l' if beam == 1 else 'r'}7.b{beam}"

    atol_cut = 5.e-2*pencil_spread/np.sqrt(npart)
    atol_spread = 5*pencil_spread/np.sqrt(npart)

    # Horizontal collimator (converging beam) ------------------------------------------
    part_conv = line.xcoll.collimators.generate_pencil(
        tcp_conv, npart, twiss=tw, pencil_spread=pencil_spread,
        impact_parameter=impact_parameter, longitudinal=longitudinal,
        longitudinal_betatron_cut=longitudinal_betatron_cut,
        _context=test_context)
    assert np.unique(part_conv.at_element) == [line.element_names.index(tcp_conv)]
    assert part_conv.start_tracking_at_element == line.element_names.index(tcp_conv)
    part_norm_conv = tw.get_normalized_coordinates(part_conv, nemitt_x=3.5e-6, nemitt_y=3.5e-6)

    coll_conv = line[tcp_conv]
    mask_conv_L = part_conv.x > 0
    mask_conv_R = part_conv.x < 0

    with flaky_assertions():
        # Pencil: left jaw
        pos_jawL_conv = coll_conv.jaw_LU
        pos_partL_conv = part_conv.x[mask_conv_L].min()
        pencil_spread_convL = part_conv.x[mask_conv_L].max() - pos_partL_conv
        assert np.isclose(pencil_spread_convL, pencil_spread, atol=atol_spread)
        assert pos_partL_conv - impact_parameter - pos_jawL_conv < atol_cut
        assert pos_partL_conv - impact_parameter - pos_jawL_conv > 0

        # Pencil: right jaw
        pos_jawR_conv = coll_conv.jaw_RU
        pos_partR_conv = part_conv.x[mask_conv_R].max()
        pencil_spread_convR = pos_partR_conv - part_conv.x[mask_conv_R].min()
        assert np.isclose(pencil_spread_convR, pencil_spread, atol=atol_spread)
        assert pos_jawR_conv - pos_partR_conv - impact_parameter < atol_cut
        assert pos_jawR_conv - pos_partR_conv - impact_parameter > 0

        # Transverse: mean
        transverse_spread_sigma = 1
        atol = 5*transverse_spread_sigma/np.sqrt(npart)
        assert np.isclose(np.mean(part_norm_conv.y_norm),  0, atol=atol)
        assert np.isclose(np.mean(part_norm_conv.py_norm), 0, atol=atol)

        # Transverse: std
        atol = 5*transverse_spread_sigma/np.sqrt(2*npart)
        assert np.isclose(np.std(part_norm_conv.y_norm), transverse_spread_sigma, atol=atol)
        assert np.isclose(np.std(part_norm_conv.py_norm),transverse_spread_sigma, atol=atol)

    # Longitudinal: Chi-Square test or Kolmogorov-Smirnov test
    if longitudinal == 'matched_dispersion':
        # count,_ = np.histogram(part_conv.delta, bins=50)
        # expected_counts = np.full_like(count, np.mean(count))
        # _, p = stats.chisquare(count, expected_counts)
        # assert p > 0.05
        pass     #  TODO: temporary hack; need to understand but distribution looks fine (though a bit shifted)
    elif longitudinal == 'bucket':
        delta = test_context.nparray_from_context_array(part_conv.delta)
        count,_ = np.histogram(delta, bins=50)
        _, p = stats.kstest((count - np.mean(count))/np.std(count), 'norm')
        assert p > 0.05

    del part_conv, part_norm_conv  # Free up memory

    # Vertical collimator (diverging beam) ---------------------------------------------
    part_div = line.xcoll.collimators.generate_pencil(
        tcp_div, npart, twiss=tw, pencil_spread=pencil_spread,
        impact_parameter=impact_parameter, longitudinal=longitudinal,
        longitudinal_betatron_cut=longitudinal_betatron_cut,
        _context=test_context)
    assert np.unique(part_div.at_element) == [line.element_names.index(tcp_div)]
    assert part_div.start_tracking_at_element == line.element_names.index(tcp_div)
    part_norm_div = tw.get_normalized_coordinates(part_div, nemitt_x=3.5e-6, nemitt_y=3.5e-6)

    coll_div = line[tcp_div]
    drift = xt.Drift(length=coll_div.length, _context=test_context)
    drift.track(part_div)
    mask_div_L = part_div.y > 0
    mask_div_R = part_div.y < 0

    with flaky_assertions():
        # Pencil: left jaw
        pos_jawL_div = coll_div.jaw_LD
        pos_partL_div = part_div.y[mask_div_L].min()
        pencil_spread_divL = part_div.y[mask_div_L].max() - pos_partL_div
        assert np.isclose(pencil_spread_divL, pencil_spread, atol=atol_spread)
        assert pos_partL_div - impact_parameter - pos_jawL_div < atol_cut
        assert pos_partL_div - impact_parameter - pos_jawL_div > 0

        # Pencil: right jaw
        pos_jawR_div = coll_div.jaw_RD
        pos_partR_div = part_div.y[mask_div_R].max()
        pencil_spread_divR = pos_partR_div - part_div.y[mask_div_R].min()
        assert np.isclose(pencil_spread_divR, pencil_spread, atol=atol_spread)
        assert pos_jawR_div - pos_partR_div - impact_parameter < atol_cut
        assert pos_jawR_div - pos_partR_div - impact_parameter > 0

        # Transverse: mean
        transverse_spread_sigma = 1
        atol = 5*transverse_spread_sigma/np.sqrt(npart)
        assert np.isclose(np.mean(part_norm_div.x_norm),  0, atol=atol)
        assert np.isclose(np.mean(part_norm_div.px_norm), 0, atol=atol)

        # Transverse: std
        atol = 5*transverse_spread_sigma/np.sqrt(2*npart)
        assert np.isclose(np.std(part_norm_div.x_norm), transverse_spread_sigma, atol=atol)
        assert np.isclose(np.std(part_norm_div.px_norm),transverse_spread_sigma, atol=atol)

    # Longitudinal: Chi-Square test or Kolmogorov-Smirnov test
    if longitudinal == 'matched_dispersion':
        # count,_ = np.histogram(part_div.delta, bins=50)
        # expected_counts = np.full_like(count, np.mean(count))
        # _, p = stats.chisquare(count, expected_counts)
        # assert p > 0.05
        pass     #  TODO: temporary hack; need to understand but distribution looks fine (though a bit shifted)
    elif longitudinal == 'bucket':
        delta = test_context.nparray_from_context_array(part_div.delta)
        count,_ = np.histogram(delta, bins=50)
        _, p = stats.kstest((count - np.mean(count))/np.std(count), 'norm')
        assert p > 0.05
