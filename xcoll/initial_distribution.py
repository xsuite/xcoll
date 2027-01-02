# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2025.                 #
# ######################################### #

import numpy as np
from warnings import warn

import xtrack as xt
import xpart as xp
import xobjects as xo

from .beam_elements import collimator_classes, BaseCrystal


def generate_pencil_on_collimator(line, name, num_particles, *, side='+-', pencil_spread=1e-6,
                                  impact_parameter=0, sigma_z=7.61e-2, twiss=None, longitudinal=None,
                                  longitudinal_betatron_cut=None, _capacity=None, tw=None,
                                  _longitudinal_coords=None, **kwargs):
    """Generate a pencil beam on a collimator."""

    # Do some general checks
    if not line._has_valid_tracker():
        raise ValueError("Please build tracker before generating pencil distribution!")
    coll = line[name]
    if not isinstance(coll, tuple(collimator_classes)):
        raise ValueError("Need to provide a valid collimator!")
    if not coll.optics_ready():
        raise ValueError("Need to assign optics to collimators before generating pencil distribution!")
    context = kwargs.pop('_context', None)
    if context is None:
        context = coll._buffer.context

    num_particles = int(num_particles)
    if _capacity is None and _longitudinal_coords is None:
        types = set(line.tracker._tracker_data_base._line_table.element_type)
        if any(t.startswith(('Fluka', 'Geant4')) for t in types):
            _capacity = 5*num_particles

    # Define the plane (angles and tolerance in radians)
    angle = coll.angle_rad
    if abs(np.mod(angle-np.pi/2, np.pi)-np.pi/2) < np.deg2rad(1e-6):
        plane = 'x'
        transv_plane = 'y'
    elif abs(np.mod(angle, np.pi)-np.pi/2) < np.deg2rad(1e-6):
        plane = 'y'
        transv_plane = 'x'
    else:
        raise NotImplementedError("Pencil beam on a skew collimator not yet supported!")

    if coll.side == 'left':
        if side == '-':
            raise ValueError("Cannot generate a pencil on the right jaw of a left-"
                             "sided collimator!")
        side = '+'
    if coll.side == 'right':
        if side == '+':
            raise ValueError("Cannot generate a pencil on the left jaw of a right-"
                             "sided collimator!")
        side = '-'

    if tw is not None:
        warn("The argument tw is deprecated. Please use twiss instead.", FutureWarning)
        if twiss is None:
            twiss = tw

    if twiss is None:
        twiss = line.twiss()

    # Longitudinal plane
    if _longitudinal_coords:
        zeta = _longitudinal_coords[0]
        delta = _longitudinal_coords[1]

    else:
        zeta, delta = _generate_longitudinal_dist(line, num_particles, sigma_z, longitudinal)

        # Generate 4D coordinates
        # TODO: there is some looping in the calculation here and in xpart. Can it be improved?
        if side == '+-':
            num_plus = int(num_particles/2)
            num_min  = int(num_particles - num_plus)
            zeta_plus = zeta[:num_plus] if hasattr(zeta, '__iter__') else zeta
            zeta_min  = zeta[num_plus:] if hasattr(zeta, '__iter__') else zeta
            delta_plus = delta[:num_plus] if hasattr(delta, '__iter__') else delta
            delta_min  = delta[num_plus:] if hasattr(delta, '__iter__') else delta
            if _capacity:
                _capacity_plus = int(_capacity/2)
                _capacity_min  = int(_capacity - _capacity_plus)
            else:
                _capacity_plus = None
                _capacity_min  = None
            part_plus = generate_pencil_on_collimator(line=line, name=name, num_particles=num_plus,
                                impact_parameter=impact_parameter, _capacity=_capacity_plus,
                                side='+', pencil_spread=pencil_spread, twiss=twiss,
                                _longitudinal_coords=[zeta_plus, delta_plus],
                                _context=context, **kwargs)
            part_min = generate_pencil_on_collimator(line=line, name=name, num_particles=num_min,
                                impact_parameter=impact_parameter, _capacity=_capacity_min,
                                side='-', pencil_spread=pencil_spread, twiss=twiss,
                                _longitudinal_coords=[zeta_min, delta_min],
                                _context=context, **kwargs)

            part = xt.Particles.merge([part_plus, part_min], _context=context)
            part.start_tracking_at_element = part_plus.start_tracking_at_element
            assert part.start_tracking_at_element == part_min.start_tracking_at_element
            return part

    pencil, p_pencil, transverse_norm, p_transverse_norm, match_at_exit, match_at_element, tw_at_s = \
                    _generate_4D_pencil_one_jaw(line, name, num_particles, plane, side,
                                                impact_parameter, pencil_spread, twiss, **kwargs)

    # Reuse local optics unless the caller overrides particle-building options.
    if len(tw_at_s.s) == 1 and kwargs.keys() <= {'method'} and (
            kwargs.get('method', tw_at_s.method) == tw_at_s.method):
        tw_init = tw_at_s.get_twiss_init(at_element=0)
        kwargs = dict(kwargs, W_matrix=tw_init.W_matrix, particle_on_co=tw_init.particle_on_co)

    # Build the particles
    if plane == 'x':
        part = line.build_particles(
                x=pencil, px=p_pencil, y_norm=transverse_norm, py_norm=p_transverse_norm,
                zeta=zeta, delta=delta, nemitt_x=coll.reference_optics.nemitt_x, nemitt_y=coll.reference_optics.nemitt_y,
                at_element=match_at_element, _capacity=_capacity, _context=context,
                **kwargs)
    else:
        part = line.build_particles(
                x_norm=transverse_norm, px_norm=p_transverse_norm, y=pencil, py=p_pencil,
                zeta=zeta, delta=delta, nemitt_x=coll.reference_optics.nemitt_x, nemitt_y=coll.reference_optics.nemitt_y,
                at_element=match_at_element, _capacity=_capacity, _context=context,
                **kwargs)

    part._init_random_number_generator()

    if match_at_exit:
        dri = xt.Drift(length=-coll.length, _context=part._context)
        dri.track(part)
        entrance_index = line.element_names.index(name)
        part.start_tracking_at_element = entrance_index
        part.at_element -= match_at_element - entrance_index

    return part


def generate_delta_from_dispersion(line, at_element, *, plane, position_mm,
                                   nemitt_x=None, nemitt_y=None, gemitt_x=None, gemitt_y=None,
                                   twiss=None, betatron_cut=0, match_at_front=True):
    """Generate momentum offsets using the optics at the selected element face.

    Supply one emittance per transverse mode, in normalised or geometric units.
    """
    from .optics import _validate_positive_real
    emittances = {}
    for mode, nemitt, gemitt in (('x', nemitt_x, gemitt_x), ('y', nemitt_y, gemitt_y)):
        if nemitt is not None and gemitt is not None:
            raise ValueError(f'Cannot provide both nemitt_{mode} and gemitt_{mode}.')
        if nemitt is None and gemitt is None:
            raise ValueError(f'Provide nemitt_{mode} or gemitt_{mode}.')
        key, value = ((f'nemitt_{mode}', nemitt) if gemitt is None
                      else (f'gemitt_{mode}', gemitt))
        emittances[key] = _validate_positive_real(value, key)
    if line.tracker is None:
        raise ValueError("Need to build tracker first!")
    if not hasattr(betatron_cut, '__iter__'):
        if hasattr(position_mm, '__iter__'):
            betatron_cut = np.full_like(position_mm, betatron_cut)
    elif not hasattr(position_mm, '__iter__'):
        position_mm = np.full_like(betatron_cut, position_mm)
    elif len(position_mm) != len(betatron_cut):
        raise ValueError
    if plane not in ['x', 'y']:
        raise ValueError("The variable 'plane' needs to be either 'x' or 'y'!")

    if twiss is None:
        twiss = line.twiss()

    # Do not pass new keywords on the legacy normalised-only path.
    beam_sizes = twiss.get_beam_covariance(**emittances)
    rows = slice(at_element, f'{at_element}>>1')
    face = 0 if match_at_front else 1
    sigma = beam_sizes.rows[rows][f'sigma_{plane}'][face]
    local = twiss.rows[rows]
    delta = (position_mm - betatron_cut*sigma - local[plane][face])
    delta /= local[f'd{plane}'][face]

    return delta


def _generate_4D_pencil_one_jaw(line, name, num_particles, plane, side, impact_parameter,
                                pencil_spread, twiss=None, **kwargs):
    coll = line[name]

    # Is it converging or diverging?
    # TODO: dispersion might change this
    # TODO: skew collimators
    tolerance_tilt = 1e-12 # 0.1 urad tolerance on jaw tilt  =>  we prioritise converging
    divergence = coll.divergence
    if side == '+':
        if isinstance(coll, BaseCrystal):
            # A pencil on the crystal should always be upstream
            is_converging = True
            pencil_pos = coll.jaw_U + impact_parameter
        else:
            betatron_angle = coll.gap_L * divergence
            is_converging = coll.tilt_L_rad + tolerance_tilt >= betatron_angle
            print(f"Left jaw of collimator {name} is {'con' if is_converging else 'di'}verging.")
            if is_converging:
                pencil_pos = coll.jaw_LU + impact_parameter
            else:
                pencil_pos = coll.jaw_LD + impact_parameter
    elif side == '-':
        if isinstance(coll, BaseCrystal):
            # A pencil on the crystal should always be upstream
            is_converging = True
            pencil_pos = coll.jaw_U - impact_parameter
        else:
            betatron_angle = coll.gap_R * divergence
            is_converging = coll.tilt_R_rad - tolerance_tilt <= betatron_angle
            print(f"Right jaw of collimator {name} is {'con' if is_converging else 'di'}verging.")
            if is_converging:
                pencil_pos = coll.jaw_RU - impact_parameter
            else:
                pencil_pos = coll.jaw_RD - impact_parameter
    else:
        raise ValueError(f"Sinde {side} not supported in  _generate_4D_pencil_one_jaw!")

    if is_converging:
        # pencil at front of jaw
        tw_at_s = twiss.rows[name]
        match_at_element = line.element_names.index(name)
    else:
        # pencil at back of jaw
        tw_at_s = twiss.rows[f'{name}>>1']
        # Xpart interprets string element names as regular expressions. Use the
        # index here, since a following drift can have a name such as ||drift_1.
        match_at_element = line.element_names.index(name) + 1

    beam_sizes = tw_at_s.get_beam_covariance(nemitt_x=coll.reference_optics.nemitt_x,
                                             nemitt_y=coll.reference_optics.nemitt_y)
    sigma = beam_sizes[f'sigma_{plane}'][0]
    dr_sigmas = pencil_spread/sigma

    # Xpart constructs the pencil using NumPy. Keep these intermediate
    # particles on the host even when the line is on an accelerator. The
    # destination context is used only for the final particles.
    if not isinstance(line._context, xo.ContextCpu):
        if len(tw_at_s.s) == 1 and kwargs.keys() <= {'method'} and (
                kwargs.get('method', tw_at_s.method) == tw_at_s.method):
            tw_init = tw_at_s.get_twiss_init(at_element=0)
            kwargs = dict(kwargs, W_matrix=tw_init.W_matrix,
                          particle_on_co=tw_init.particle_on_co)
        kwargs = dict(kwargs, _context=xo.context_default)

    # Collimator plane: generate pencil distribution
    pencil, p_pencil = xp.generate_2D_pencil_with_absolute_cut(
                        num_particles, plane=plane, absolute_cut=pencil_pos, line=line,
                        dr_sigmas=dr_sigmas, nemitt_x=coll.reference_optics.nemitt_x, nemitt_y=coll.reference_optics.nemitt_y,
                        at_element=match_at_element, side=side, twiss=tw_at_s, **kwargs
                       )

    # Other plane: generate gaussian distribution in normalized coordinates
    transverse_norm   = np.random.normal(size=num_particles)
    p_transverse_norm = np.random.normal(size=num_particles)

    return pencil, p_pencil, transverse_norm, p_transverse_norm, not is_converging, match_at_element, tw_at_s


def _generate_longitudinal_dist(line, num_particles, sigma_z, longitudinal):
    # TODO: make this more general, make this better
    if longitudinal is None:
        return 0, 0
    elif longitudinal == 'matched_dispersion':
        raise NotImplementedError
        # if longitudinal_betatron_cut is None:
        #     cut = 0
        # else:
        #     cut = np.random.uniform(-longitudinal_betatron_cut, longitudinal_betatron_cut,
        #                             num_particles)
        # delta = generate_delta_from_dispersion(line, name, plane=plane, position_mm=pencil,
        #                                        nemitt_x=nemitt_x, nemitt_y=nemitt_y, twiss=tw,
        #                                        betatron_cut=cut, match_at_front=is_converging)
        # zeta  = 0
    elif longitudinal == 'bucket':
        return xp.generate_longitudinal_coordinates(
                num_particles=num_particles, distribution='gaussian', sigma_z=sigma_z, line=line
        )
    elif not hasattr(longitudinal, '__iter__'):
        raise ValueError
    elif len(longitudinal) != 2:
        raise ValueError
    elif isinstance(longitudinal, str):
        raise ValueError
    elif isinstance(longitudinal, dict):
        return longitudinal['zeta'], longitudinal['delta']
    else:
        return longitudinal[0], longitudinal[1]
