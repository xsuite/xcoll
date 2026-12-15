# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2024.                 #
# ######################################### #

import numpy as np
from warnings import warn

import xobjects as xo
import xtrack as xt

from ..interaction_record import InteractionRecord
from ..general import _pkg_root
from ..headers.particle_states import particle_states_src
from ..optics import (_select_optics_rows, _empty_reference_optics,
                      _validate_reference_emittance, _normalized_emittance, _UNSET)


OPEN_JAW = 3
OPEN_GAP = 999


def _convert_angle(value, converter):
    if value is None:
        return None
    if isinstance(value, (str, bytes)):
        raise TypeError('An angle must be numeric.')
    if isinstance(value, np.ndarray) and value.ndim == 0:
        return converter(value.item())
    if hasattr(value, '__iter__'):
        return [_convert_angle(vv, converter) for vv in value]
    return converter(value)


def _warn_legacy_angular(name):
    unit = 'degrees' if name.startswith('angle') else 'radians'
    warn(f"`{name}` is deprecated and will be removed in a future release. "
         f"It still uses {unit}. Use `{name}_rad` or `{name}_deg` instead.",
         FutureWarning, stacklevel=3)


def _deserialise_angular_kwargs(dct, *, jaw_sides=False):
    # Permanent file-format compatibility, independent of the Python API:
    # legacy angle keys ALWAYS mean degrees, and legacy tilt keys ALWAYS mean
    # radians. Keep this reader after the deprecated Python names are removed.
    # New dictionaries use angle_deg and tilt_rad. Reading old files is not deprecated.
    dct = dct.copy()
    suffixes = ('', '_L', '_R') if jaw_sides else ('',)
    for quantity, unit in [('angle', 'deg'), ('tilt', 'rad')]:
        for suffix in suffixes:
            name = quantity + suffix
            if name not in dct:
                continue
            if name + '_rad' in dct or name + '_deg' in dct:
                raise ValueError(f"Conflicting angular units for `{name}` in element dictionary.")
            dct[name + '_' + unit] = dct.pop(name)
    return dct


def _normalise_angular_kwargs(kwargs, *, jaw_sides=False):
    # Canonical constructor keys: angle[_L/R]_rad and tilt[_L/R]_rad.
    kwargs = kwargs.copy()
    suffixes = ('', '_L', '_R') if jaw_sides else ('',)
    for quantity in ('angle', 'tilt'):
        for suffix in suffixes:
            name = quantity + suffix
            keys = [key for key in (name, name + '_rad', name + '_deg') if key in kwargs]
            if len(keys) > 1:
                raise ValueError(f"Use only one of `{name}`, `{name}_rad` or `{name}_deg`.")
            if not keys:
                continue
            key = keys[0]
            value = kwargs.pop(key)
            if key == name:
                _warn_legacy_angular(name)
            if key.endswith('_deg') or (quantity == 'angle' and key == name):
                value = _convert_angle(value, np.deg2rad)
            kwargs[name + '_rad'] = value
    return kwargs


def _split_legacy_emittance(val):
    if val is None:
        return None, None
    if not hasattr(val, '__iter__'):
        return val, val
    if len(val) == 1:
        return val[0], val[0]
    if len(val) != 2:
        raise ValueError("Need one or two reference emittances.")
    return val[0], val[1]


def _pop_reference_emittances(kwargs):
    """Extract pending normalised emittances before Xobjects construction."""
    if 'emittance' in kwargs:
        warn("`emittance` is deprecated as an element constructor argument. "
             "Use `nemitt_x` and `nemitt_y` instead.", FutureWarning, stacklevel=3)
        if 'nemitt_x' in kwargs or 'nemitt_y' in kwargs:
            raise ValueError("Cannot provide both `emittance` and `nemitt_x`/`nemitt_y`.")
        return _split_legacy_emittance(kwargs.pop('emittance'))
    return kwargs.pop('nemitt_x', None), kwargs.pop('nemitt_y', None)


# TODO:
#      We want these elements to behave as if 'iscollective = True' when doing twiss etc (because they would ruin the CO),
#      but as if 'iscollective = False' for normal tracking as it is natively in C...
#      Currently this is achieved with the hack '_tracking' which defaults to False after installation in the line, and is
#      only activated around the track command. Furthermore, because of 'iscollective = False' we need to specify
#      get_backtrack_element. We want it nicer..

class InvalidXcoll(xt.BeamElement):
    _xofields = {
        'length': xo.Float64
    }

    isthick = True
    needs_rng = False
    allow_track = False
    behaves_like_drift = True
    allow_rot_and_shift = False
    allow_loss_refinement = True
    skip_in_loss_location_refinement = True

    # InvalidXcoll catches unallowed cases, like backtracking through a collimator
    _extra_c_sources = [
        particle_states_src,
        _pkg_root.joinpath('headers','checks.h')
    ]

    _depends_on = [xt.RandomRutherford]  # Needed for checks

    def __init__(self, **kwargs):
        super().__init__(**kwargs)

    def get_backtrack_element(self, _context=None, _buffer=None, _offset=None):
        return self.__class__(length=-self.length,
                              _context=_context, _buffer=_buffer, _offset=_offset)


class BaseBlock(xt.BeamElement):
    _xofields = {
        'length':                    xo.Float64,
        'active':                    xo.Int8,
        '_tracking':                 xo.Int8,
        '_record_interactions':      xo.Int8,
        '_acc_ionisation_loss':      xo.Float64,  # TODO: this is not very robust, for when a track is done with new particles etc
        '_acc_ionisation_loss_sec':  xo.Float64
    }

    isthick = True
    needs_rng = False
    allow_track = False
    allow_double_sided = True
    behaves_like_drift = True
    allow_rot_and_shift = False
    allow_loss_refinement = True
    skip_in_loss_location_refinement = True

    _depends_on = [InvalidXcoll]

    _noexpr_fields = {'name'}
    _skip_in_to_dict  = ['_tracking', '_record_interactions',
                         '_acc_ionisation_loss', '_acc_ionisation_loss_sec']
    _store_in_to_dict = ['name', 'record_impacts', 'record_exits',
                         'record_scatterings', 'mark_scattered_particles']
    _internal_record_class = InteractionRecord
    _allowed_fields_when_frozen = ['_tracking', '_record_interactions',
                            '_acc_ionisation_loss', '_acc_ionisation_loss_sec',
                            'record_scatterings', 'mark_scattered_particles',
                            'record_impacts', 'record_exits', 'io_buffer',
                            'record']

    # This is an abstract class and cannot be instantiated
    def __new__(cls, *args, **kwargs):
        if cls is BaseBlock:
            raise Exception("Abstract class `BaseBlock` cannot be instantiated!")
        instance = super().__new__(cls)
        return instance

    def __init__(self, **kwargs):
        to_assign = {}
        if '_xobject' not in kwargs:
            # Set name (useful for bookkeeping like in FLUKA)
            to_assign['name'] = kwargs.pop('name', None)
            # Set active
            kwargs.setdefault('active', True)
            kwargs.setdefault('_tracking', True)
            kwargs.setdefault('_acc_ionisation_loss', 0.)
            kwargs.setdefault('_acc_ionisation_loss_sec', 0.)
            to_assign['record_impacts'] = kwargs.pop('record_impacts', False)
            to_assign['record_exits'] = kwargs.pop('record_exits', False)
            to_assign['record_scatterings'] = kwargs.pop('record_scatterings', False)
            to_assign['mark_scattered_particles'] = kwargs.pop('mark_scattered_particles', False)
        super().__init__(**kwargs)
        # Careful: non-xofields are not passed correctly between copy's / to_dict. This messes with flags etc..
        # We also have to manually initialise them for xobject generation
        for key, val in to_assign.items():
            setattr(self, key, val)
        BaseBlock._verify_consistency(self)

    def copy(self, **kwargs):
        # Temporarily detach the line to avoid recursively copying it in
        # HybridClass.copy(). Retain the original association for the deprecated
        # element-level distribution API until that API is removed.
        if '_line' in self.__dict__:
            line = self.__dict__.pop('_line')
            try:
                obj = super().copy(**kwargs)
            finally:
                self._line = line
            obj._line = line
        else:
            obj = super().copy(**kwargs)
        obj.name = self.name
        return obj

    def to_dict(self, **kwargs):
        out = super().to_dict(**kwargs)
        # Store only the pending normalised emittances, not the optics rows.
        # Do not access deprecated element-level properties.
        if hasattr(self, 'reference_optics'):
            ref = self.reference_optics
            if ref.nemitt_x is not None:
                out['nemitt_x'] = ref.nemitt_x
            if ref.nemitt_y is not None:
                out['nemitt_y'] = ref.nemitt_y
        return out

    @property
    def name(self):
        if not hasattr(self, '_name'):
            self._name = None
        return self._name

    @name.setter
    def name(self, val):
        self._name = val

    def enable_scattering(self):
        if hasattr(self, '_tracking'):
            if hasattr(self, 'optics_ready') and not self.optics_ready() and \
            (hasattr(self, '_gap_L_set_manually') and self._gap_L_set_manually() \
            or hasattr(self, '_gap_R_set_manually') and self._gap_R_set_manually() \
            or hasattr(self, '_gap_set_manually') and self._gap_set_manually()):
                raise ValueError("Gap set but optics not yet assigned! "
                               + "Cannot enable scattering.")
            self._tracking = True

    def disable_scattering(self):
        if hasattr(self, '_tracking'):
            self._tracking = False

    @property
    def record_impacts(self):
        return bool(self._record_interactions % 2)

    @record_impacts.setter
    def record_impacts(self, val):
        if not isinstance(val, bool):
            raise ValueError("`record_impacts` must be a boolean value.")
        if val and not self.record_impacts:
            self._record_interactions += 1
        elif not val and self.record_impacts:
            self._record_interactions -= 1

    @property
    def record_exits(self):
        return bool((self._record_interactions >> 1) % 2)

    @record_exits.setter
    def record_exits(self, val):
        if not isinstance(val, bool):
            raise ValueError("`record_exits` must be a boolean value.")
        if val and not self.record_exits:
            self._record_interactions += 2
        elif not val and self.record_exits:
            self._record_interactions -= 2

    @property
    def record_scatterings(self):
        return bool((self._record_interactions >> 2) % 2)

    @record_scatterings.setter
    def record_scatterings(self, val):
        if not isinstance(val, bool):
            raise ValueError("`record_scatterings` must be a boolean value.")
        if val and not self.record_scatterings:
            self._record_interactions += 4
        elif not val and self.record_scatterings:
            self._record_interactions -= 4

    @property
    def mark_scattered_particles(self):
        return bool((self._record_interactions >> 3) % 2)

    @mark_scattered_particles.setter
    def mark_scattered_particles(self, val):
        # If True, we flag particles that have hit a collimator and survived
        if not isinstance(val, bool):
            raise ValueError("`mark_scattered_particles` must be a boolean value.")
        if val and not self.mark_scattered_particles:
            self._record_interactions += 8
        elif not val and self.mark_scattered_particles:
            self._record_interactions -= 8

    def _verify_consistency(self):
        assert isinstance(self.active, bool) or self.active in [0, 1]
        assert self._record_interactions in list(range(16))

    def get_backtrack_element(self, _context=None, _buffer=None, _offset=None):
        return InvalidXcoll(length=-self.length,
                              _context=_context, _buffer=_buffer, _offset=_offset)


class BaseCollimator(BaseBlock):
    _xofields = {**BaseBlock._xofields,
        # Collimator angle
        '_sin_zL':        xo.Float64,
        '_cos_zL':        xo.Float64,
        '_sin_zR':        xo.Float64,
        '_cos_zR':        xo.Float64,
        '_sin_zDiff':     xo.Float64, # Angle of right jaw: difference with respect to angle of left jaw
        '_cos_zDiff':     xo.Float64,
        '_jaws_parallel': xo.Int8,
        # Jaw corners (this is the x-coordinate in the rotated frame)
        '_jaw_LU':        xo.Float64,  # left upstream
        '_jaw_RU':        xo.Float64,  # right upstream
        '_jaw_LD':        xo.Float64,  # left downstream
        '_jaw_RD':        xo.Float64,  # right downstream
        # Tilts (superfluous but added to speed up calculations)
        '_sin_yL':        xo.Float64,
        '_cos_yL':        xo.Float64,
        '_tan_yL':        xo.Float64,
        '_sin_yR':        xo.Float64,
        '_cos_yR':        xo.Float64,
        '_tan_yR':        xo.Float64,
        # Other
        '_side':          xo.Int8,
    }

    isthick = True
    needs_rng = False
    allow_track = False
    allow_double_sided = True
    behaves_like_drift = True
    allow_rot_and_shift = False
    allow_loss_refinement = True
    skip_in_loss_location_refinement = True

    _depends_on = [BaseBlock]

    _noexpr_fields = {'align', 'side', 'name'}
    _skip_in_to_dict  = [*BaseBlock._skip_in_to_dict,
                         *[f for f in _xofields if f.startswith('_')]]
    _store_in_to_dict = [*BaseBlock._store_in_to_dict, 'angle_deg', 'jaw', 'tilt_rad', 'gap',
                         'side', 'align']
    _internal_record_class = BaseBlock._internal_record_class
    _allowed_fields_when_frozen = BaseBlock._allowed_fields_when_frozen


    # This is an abstract class and cannot be instantiated
    def __new__(cls, *args, **kwargs):
        if cls is BaseCollimator:
            raise Exception("Abstract class `BaseCollimator` cannot be instantiated!")
        instance = super().__new__(cls)
        return instance

    @classmethod
    def from_dict(cls, dct, **kwargs):
        dct = _deserialise_angular_kwargs(dct, jaw_sides=True)
        return super().from_dict(dct, **kwargs)

    def __init__(self, **kwargs):
        to_assign = {}
        reference_emittances = None
        if '_xobject' not in kwargs:
            reference_emittances = _pop_reference_emittances(kwargs)
            kwargs = _normalise_angular_kwargs(kwargs, jaw_sides=True)
            # Set side
            to_assign['side'] = kwargs.pop('side', 'both')

            # Set angle
            if 'angle_rad' in kwargs:
                for key in ['angle_L_rad', 'angle_R_rad']:
                    if key in kwargs:
                        raise ValueError(f"Cannot use both `angle_rad` and `{key}`!")
                to_assign['angle_rad'] = kwargs.pop('angle_rad')
            else:
                to_assign['angle_L_rad'] = kwargs.pop('angle_L_rad', 0)
                to_assign['angle_R_rad'] = kwargs.pop('angle_R_rad', 0)

            # We do not allow any combination of jaw_ and gap_ attributes
            # (except when jaw=..., gap=None or jaw=None, gap=... is used, as this is how the colldb installs it)
            kwargs = {kk: vv for kk, vv in kwargs.items() if not vv is None}

            # Set jaw
            if 'jaw' in kwargs:
                for key in ['jaw_L', 'jaw_R', 'jaw_LU', 'jaw_LD', 'jaw_RU', 'jaw_RD', 'gap', 'gap_L', 'gap_R']:
                    if key in kwargs:
                        raise ValueError(f"Cannot use both `jaw` and `{key}`!")
                if hasattr(kwargs['jaw'], '__iter__') and hasattr(kwargs['jaw'][0], '__iter__'):
                    for key in ['tilt_rad', 'tilt_L_rad', 'tilt_R_rad']:
                        if key in kwargs:
                            raise ValueError(f"Cannot specify jaw corners and `{key}`!")
                to_assign['jaw'] = kwargs.pop('jaw')
            elif 'jaw_L' in kwargs or 'jaw_R' in kwargs:
                for key in ['jaw_LU', 'jaw_LD', 'jaw_RU', 'jaw_RD', 'gap', 'gap_L', 'gap_R']:
                    if key in kwargs:
                        raise ValueError(f"Cannot use `jaw_L` or `jaw_R` together with `{key}`!")
                to_assign['jaw_L'] = kwargs.pop('jaw_L', None)
                to_assign['jaw_R'] = kwargs.pop('jaw_R', None)
            elif 'jaw_LU' in kwargs or 'jaw_LD' in kwargs or 'jaw_RU' in kwargs or 'jaw_RD' in kwargs:
                for key in ['tilt_rad', 'tilt_L_rad', 'tilt_R_rad', 'gap', 'gap_L', 'gap_R']:
                    if key in kwargs:
                        raise ValueError(f"Cannot use both `jaw_LU` etc with `{key}`!")
                to_assign['jaw_LU'] = kwargs.pop('jaw_LU', None)
                to_assign['jaw_RU'] = kwargs.pop('jaw_RU', None)
                to_assign['jaw_LD'] = kwargs.pop('jaw_LD', None)
                to_assign['jaw_RD'] = kwargs.pop('jaw_RD', None)
            kwargs.setdefault('_jaw_LU', OPEN_JAW)   # Important that these are initialised, in 
            kwargs.setdefault('_jaw_RU', -OPEN_JAW)  # order to keep a tilt (given together with
            kwargs.setdefault('_jaw_LD', OPEN_JAW)   # a gap) when optics are not known yet.
            kwargs.setdefault('_jaw_RD', -OPEN_JAW)

            # Set tilt
            if 'tilt_rad' in kwargs:
                for key in ['tilt_L_rad', 'tilt_R_rad']:
                    if key in kwargs:
                        raise ValueError(f"Cannot use both `tilt_rad` and `{key}`!")
                to_assign['tilt_rad'] = kwargs.pop('tilt_rad')
            elif 'tilt_L_rad' in kwargs or 'tilt_R_rad' in kwargs:
                to_assign['tilt_L_rad'] = kwargs.pop('tilt_L_rad', None)
                to_assign['tilt_R_rad'] = kwargs.pop('tilt_R_rad', None)
            kwargs.setdefault('_sin_yL', 0)
            kwargs.setdefault('_cos_yL', 1)
            kwargs.setdefault('_sin_yR', 0)
            kwargs.setdefault('_cos_yR', 1)

            # Set gap
            if 'gap' in kwargs:
                for key in ['gap_L', 'gap_R']:
                    if key in kwargs:
                        raise ValueError(f"Cannot use both `gap` and `{key}`!")
                to_assign['gap'] = kwargs.pop('gap')
            elif 'gap_L' in kwargs or 'gap_R' in kwargs:
                to_assign['gap_L'] = kwargs.pop('gap_L', None)
                to_assign['gap_R'] = kwargs.pop('gap_R', None)
            kwargs.setdefault('_gap_L', OPEN_GAP)
            kwargs.setdefault('_gap_R', -OPEN_GAP)

            # Set others
            to_assign['align'] = kwargs.pop('align', 'upstream')

        super().__init__(**kwargs)
        self._align = 'upstream'
        self._gap_L = OPEN_GAP
        self._gap_R = -OPEN_GAP
        if not hasattr(self, '_optics'):
            self._optics = _empty_reference_optics()
        for key, val in to_assign.items():
            setattr(self, key, val)
        if reference_emittances is not None:
            ex, ey = reference_emittances
            self.set_reference_emittance(nemitt_x=ex, nemitt_y=ey)
        self._update_tilts()
        BaseCollimator._verify_consistency(self)


    # Main collimator angle
    # =====================

    @property
    def angle_rad(self):
        return self.angle_L_rad if self.angle_L_rad==self.angle_R_rad else [self.angle_L_rad, self.angle_R_rad]

    @angle_rad.setter
    def angle_rad(self, val):
        if not hasattr(val, '__iter__'):
            self.angle_L_rad = val
            self.angle_R_rad = val
        elif len(val) == 1:
            self.angle_L_rad = val[0]
            self.angle_R_rad = val[0]
        elif len(val) == 2:
            self.angle_L_rad = val[0]
            self.angle_R_rad = val[1]
        else:
            raise ValueError(f"The attribute `angle_rad` should be of the form LR or [L, R] "
                           + f"but got {val}.")

    @property
    def angle_L_rad(self):
        return np.arctan2(self._sin_zL, self._cos_zL)

    @angle_L_rad.setter
    def angle_L_rad(self, angle_L):
        self._sin_zL = np.sin(angle_L)
        self._cos_zL = np.cos(angle_L)
        if np.isclose(self.angle_R_rad, angle_L, atol=np.deg2rad(1e-8)):
            self._jaws_parallel = True
            self._sin_zDiff = 0.
            self._cos_zDiff = 1.
        else:
            self._jaws_parallel = False
            self._sin_zDiff = np.sin(self.angle_R_rad - angle_L)
            self._cos_zDiff = np.cos(self.angle_R_rad - angle_L)
        self._apply_optics()

    @property
    def angle_R_rad(self):
        return np.arctan2(self._sin_zR, self._cos_zR)

    @angle_R_rad.setter
    def angle_R_rad(self, angle_R):
        self._sin_zR = np.sin(angle_R)
        self._cos_zR = np.cos(angle_R)
        if np.isclose(self.angle_L_rad, angle_R, atol=np.deg2rad(1e-8)):
            self._jaws_parallel = True
            self._sin_zDiff = 0.
            self._cos_zDiff = 1.
        else:
            self._jaws_parallel = False
            self._sin_zDiff = np.sin(angle_R - self.angle_L_rad)
            self._cos_zDiff = np.cos(angle_R - self.angle_L_rad)
        self._apply_optics()


    @property
    def angle_deg(self):
        return self.angle_L_deg if self.angle_L_deg == self.angle_R_deg else [self.angle_L_deg, self.angle_R_deg]

    @angle_deg.setter
    def angle_deg(self, val):
        self.angle_rad = _convert_angle(val, np.deg2rad)

    @property
    def angle_L_deg(self):
        return round(np.rad2deg(self.angle_L_rad), 10)

    @angle_L_deg.setter
    def angle_L_deg(self, val):
        self.angle_L_rad = np.deg2rad(val)

    @property
    def angle_R_deg(self):
        return round(np.rad2deg(self.angle_R_rad), 10)

    @angle_R_deg.setter
    def angle_R_deg(self, val):
        self.angle_R_rad = np.deg2rad(val)

    @property
    def angle(self):
        _warn_legacy_angular('angle')
        return self.angle_deg

    @angle.setter
    def angle(self, val):
        _warn_legacy_angular('angle')
        self.angle_deg = val

    @property
    def angle_L(self):
        _warn_legacy_angular('angle_L')
        return self.angle_L_deg

    @angle_L.setter
    def angle_L(self, val):
        _warn_legacy_angular('angle_L')
        self.angle_L_deg = val

    @property
    def angle_R(self):
        _warn_legacy_angular('angle_R')
        return self.angle_R_deg

    @angle_R.setter
    def angle_R(self, val):
        _warn_legacy_angular('angle_R')
        self.angle_R_deg = val


    # Jaw attributes
    # ==============

    @property
    def jaw(self):
        if self.jaw_L is None and self.jaw_R is None:
            return None
        elif (self.side == 'left'  and self.tilt_L_rad == 0) \
        or   (self.side == 'right' and self.tilt_R_rad == 0) \
        or   (self.tilt_L_rad == 0 and self.tilt_R_rad == 0):
            return [self.jaw_L, self.jaw_R]
        else:
            return [[self.jaw_LU, self.jaw_LD], [self.jaw_RU, self.jaw_RD]]

    @jaw.setter   # Keeps the tilts unless all 4 corners are specified
    def jaw(self, val):
        if not hasattr(val, '__iter__') or len(val) == 1:
            val = val[0] if hasattr(val, '__iter__') else val
            if self.side == 'left':
                self.jaw_L = val
            elif self.side == 'right':
                # self.jaw_R = -val if val is not None else None
                self.jaw_R = val
            else:
                self.jaw_L = val
                self.jaw_R = -val if val is not None else None
            return
        elif len(val) == 2:
            if hasattr(val[0], '__iter__'):
                if hasattr(val[1], '__iter__') and len(val[0]) == 2 and len(val[1]) == 2:
                    self.jaw_LU = val[0][0]
                    self.jaw_LD = val[0][1]
                    self.jaw_RU = val[1][0]
                    self.jaw_RD = val[1][1]
                    return
            else:
                self.jaw_L = val[0]
                self.jaw_R = val[1]
                return
        # If we got here, val is incompatible
        raise ValueError(f"The attribute `jaw` should be of the form [L, R] or "
                       + f"[[LU, LD], [RU, RD], but got {val}.")

    @property
    def jaw_L(self):
        jaw_L = (self._jaw_LU + self._jaw_LD) / 2
        if not np.isclose(jaw_L, OPEN_JAW, atol=1.e-10):  # open position
            return jaw_L

    @jaw_L.setter   # This moves both jaw_LU and jaw_LD in parallel
    def jaw_L(self, val):
        if self.side == 'right' and val is not None:
            val = None
            print("Warning: Ignored value for jaw_L (right-sided collimator).")
        if val is None:
            val = OPEN_JAW
            self._gap_L = OPEN_GAP
        diff = val - (self._jaw_LU + self._jaw_LD) / 2
        self._jaw_LU += diff
        self._jaw_LD += diff
        self._update_gaps(only_L=True)

    @property
    def jaw_R(self):
        jaw_R = (self._jaw_RU + self._jaw_RD) / 2
        if not np.isclose(jaw_R, -OPEN_JAW, atol=1.e-10):  # open position
            return jaw_R

    @jaw_R.setter   # This moves both jaw_RU and jaw_RD in parallel
    def jaw_R(self, val):
        if self.side == 'left' and val is not None:
            val = None
            print("Warning: Ignored value for jaw_R (left-sided collimator).")
        if val is None:
            val = -OPEN_JAW
            self._gap_R = -OPEN_GAP
        diff = val - (self._jaw_RU + self._jaw_RD) / 2
        self._jaw_RU += diff
        self._jaw_RD += diff
        self._update_gaps(only_R=True)

    @property
    def jaw_LU(self):
        if not np.isclose((self._jaw_LU + self._jaw_LD) / 2,
                          OPEN_JAW, atol=1.e-10):  # open position
            return self._jaw_LU

    @jaw_LU.setter   # This assumes jaw_LD remains fixed, hence both jaw_L and the tilt change
    def jaw_LU(self, val):
        if self.side == 'right':
            if val is not None:
                print("Warning: Ignored value for jaw_LU (right-sided collimator).")
            return
        if val is None:
            raise ValueError("Cannot set corner to None! Use open_jaws() or set jaw_L to None.")
        self._jaw_LU = val
        self._update_tilts()   # Extra, to update tilts which are also in C for efficiency
        self._update_gaps(only_L=True)

    @property
    def jaw_LD(self):
        if not np.isclose((self._jaw_LU + self._jaw_LD) / 2,
                          OPEN_JAW, atol=1.e-10):  # open position
            return self._jaw_LD

    @jaw_LD.setter   # This assumes jaw_LU remains fixed, hence both jaw_L and the tilt change
    def jaw_LD(self, val):
        if self.side == 'right':
            if val is not None:
                print("Warning: Ignored value for jaw_LD (right-sided collimator).")
            return
        if val is None:
            raise ValueError("Cannot set corner to None! Use open_jaws() or set jaw_L to None.")
        self._jaw_LD = val
        self._update_tilts()   # Extra, to update tilts which are also in C for efficiency
        self._update_gaps(only_L=True)

    @property
    def jaw_RU(self):
        if not np.isclose((self._jaw_RU + self._jaw_RD) / 2,
                          -OPEN_JAW, atol=1.e-10):  # open position
            return self._jaw_RU

    @jaw_RU.setter   # This assumes jaw_RD remains fixed, hence both jaw_R and the tilt change
    def jaw_RU(self, val):
        if self.side == 'left':
            if val is not None:
                print("Warning: Ignored value for jaw_RU (left-sided collimator).")
            return
        if val is None:
            raise ValueError("Cannot set corner to None! Use open_jaws() or set jaw_R to None.")
        self._jaw_RU = val
        self._update_tilts()   # Extra, to update tilts which are also in C for efficiency
        self._update_gaps(only_R=True)

    @property
    def jaw_RD(self):
        if not np.isclose((self._jaw_RU + self._jaw_RD) / 2,
                          -OPEN_JAW, atol=1.e-10):  # open position
            return self._jaw_RD

    @jaw_RD.setter   # This assumes jaw_RU remains fixed, hence both jaw_R and the tilt change
    def jaw_RD(self, val):
        if self.side == 'left':
            if val is not None:
                print("Warning: Ignored value for jaw_RD (left-sided collimator).")
            return
        if val is None:
            raise ValueError("Cannot set corner to None! Use open_jaws() or set jaw_R to None.")
        self._jaw_RD = val
        self._update_tilts()   # Extra, to update tilts which are also in C for efficiency
        self._update_gaps(only_R=True)

    @property
    def jaw_s_LU(self):
        return self.length/2 * (1 - self._cos_yL)

    @property
    def jaw_s_LD(self):
        return self.length/2 * (1 + self._cos_yL)

    @property
    def jaw_s_RU(self):
        return self.length/2 * (1 - self._cos_yR)

    @property
    def jaw_s_RD(self):
        return self.length/2 * (1 + self._cos_yR)

    def open_jaws(self, keep_tilts=False):
        self.jaw_L = None
        self.jaw_R = None
        if not keep_tilts:
            self.tilt_rad = 0

    def _update_tilts(self):
        if self.side != 'right':
            if self.length > 0:
                self._sin_yL = (self._jaw_LD - self._jaw_LU) / self.length
                self._cos_yL = np.sqrt(1 - self._sin_yL**2)
                self._tan_yL = self._sin_yL / self._cos_yL
            else:
                self._sin_yL = 0.
                self._cos_yL = 1.
                self._tan_yL = 0.
        if self.side != 'left':
            if self.length > 0:
                self._sin_yR = (self._jaw_RD - self._jaw_RU) / self.length
                self._cos_yR = np.sqrt(1 - self._sin_yR**2)
                self._tan_yR = self._sin_yR / self._cos_yR
            else:
                self._sin_yR = 0.
                self._cos_yR = 1.
                self._tan_yR = 0.

    def _update_gaps(self, only_L=False, only_R=False):
        # If we had set a value for the gap manually, this needs to be updated
        # as well after setting the jaw
        if self._gap_L_set_manually() and not only_R:
            self._gap_L = self.gap_L
        if self._gap_R_set_manually() and not only_L:
            self._gap_R = self.gap_R


    # Tilt attributes
    # ===============

    @property
    def tilt_rad(self):
        if self.side == 'left':
            return self.tilt_L_rad
        elif self.side == 'right':
            return self.tilt_R_rad
        else:
            return self.tilt_L_rad if self.tilt_L_rad==self.tilt_R_rad else [self.tilt_L_rad, self.tilt_R_rad]

    @tilt_rad.setter
    def tilt_rad(self, val):
        if not hasattr(val, '__iter__') or len(val) == 1:
            val = val[0] if hasattr(val, '__iter__') else val
            if self.side == 'left':
                self.tilt_L_rad = val
            elif self.side == 'right':
                self.tilt_R_rad = val
            else:
                self.tilt_L_rad = val
                self.tilt_R_rad = val
        elif len(val) == 2:
            self.tilt_L_rad = val[0]
            self.tilt_R_rad = val[1]
        else:
            raise ValueError(f"The attribute `tilt_rad` should be of the form LR or [L, R] ")

    @property
    def tilt_L_rad(self):
        if self.side != 'right':
            return round(np.arctan2(self._sin_yL, self._cos_yL), 10)

    @tilt_L_rad.setter   # This assumes jaw_L remains fixed (hence jaw_LU and jaw_LD change)
    def tilt_L_rad(self, val):
        if val is None:
            val = 0
        if self.side == 'right' and val != 0:
            val = 0
            print("Warning: Ignored value for tilt_L (right-sided collimator).")
        if val != 0:
            print("Warning: Setting a tilt does not preserve the hierarchy, as there "
                + "will always be one corner that tightens (the tilt is applied at "
                + "the centre of the jaw).")
            if val > np.pi/2 or val < -np.pi/2:
                raise ValueError("Tilts larger than 90 degrees are not supported.")
        self._sin_yL = np.sin(val)
        self._cos_yL = np.cos(val)
        self._tan_yL = np.tan(val)
        jaw_L = (self._jaw_LU + self._jaw_LD) / 2
        self._jaw_LD = jaw_L + self._sin_yL * self.length / 2.
        self._jaw_LU = jaw_L - self._sin_yL * self.length / 2.

    @property
    def tilt_R_rad(self):
        if self.side != 'left':
            return round(np.arctan2(self._sin_yR, self._cos_yR), 10)

    @tilt_R_rad.setter   # This assumes jaw_R remains fixed (hence jaw_RU and jaw_RD change)
    def tilt_R_rad(self, val):
        if val is None:
            val = 0
        if self.side == 'left' and val != 0:
            val = 0
            print("Warning: Ignored value for tilt_R (left-sided collimator).")
        if val != 0:
            print("Warning: Setting a tilt does not preserve the hierarchy, as there "
                + "will always be one corner that tightens (the tilt is applied at "
                + "the centre of the jaw).")
            if val > np.pi/2 or val < -np.pi/2:
                raise ValueError("Tilts larger than 90 degrees are not supported.")
        self._sin_yR = np.sin(val)
        self._cos_yR = np.cos(val)
        self._tan_yR = np.tan(val)
        jaw_R = (self._jaw_RU + self._jaw_RD) / 2
        self._jaw_RD = jaw_R + self._sin_yR * self.length / 2.
        self._jaw_RU = jaw_R - self._sin_yR * self.length / 2.

    @property
    def tilt_deg(self):
        return _convert_angle(self.tilt_rad, np.rad2deg)

    @tilt_deg.setter
    def tilt_deg(self, val):
        self.tilt_rad = _convert_angle(val, np.deg2rad)

    @property
    def tilt_L_deg(self):
        return _convert_angle(self.tilt_L_rad, np.rad2deg)

    @tilt_L_deg.setter
    def tilt_L_deg(self, val):
        self.tilt_L_rad = _convert_angle(val, np.deg2rad)

    @property
    def tilt_R_deg(self):
        return _convert_angle(self.tilt_R_rad, np.rad2deg)

    @tilt_R_deg.setter
    def tilt_R_deg(self, val):
        self.tilt_R_rad = _convert_angle(val, np.deg2rad)

    @property
    def tilt(self):
        _warn_legacy_angular('tilt')
        return self.tilt_rad

    @tilt.setter
    def tilt(self, val):
        _warn_legacy_angular('tilt')
        self.tilt_rad = val

    @property
    def tilt_L(self):
        _warn_legacy_angular('tilt_L')
        return self.tilt_L_rad

    @tilt_L.setter
    def tilt_L(self, val):
        _warn_legacy_angular('tilt_L')
        self.tilt_L_rad = val

    @property
    def tilt_R(self):
        _warn_legacy_angular('tilt_R')
        return self.tilt_R_rad

    @tilt_R.setter
    def tilt_R(self, val):
        _warn_legacy_angular('tilt_R')
        self.tilt_R_rad = val


    # Optics
    # ======

    @property
    def optics(self):
        # Legacy callers expect None until full optics are assigned.
        ref = self.reference_optics
        return ref if len(ref) else None

    @property
    def reference_optics(self):
        return self._optics

    def optics_ready(self):
        ref = self.reference_optics
        return (len(ref) > 0 and ref.nemitt_x is not None
                and ref.nemitt_y is not None and ref.beta_gamma_rel is not None)

    def assign_optics(self, *, nemitt_x=None, nemitt_y=None, gemitt_x=None, gemitt_y=None,
                      beta_gamma_rel=None, name=None, twiss=None,
                      twiss_upstream=None, twiss_downstream=None, reference_optics=None):
        """Assign precomputed optics without accessing a line.

        `reference_optics` is a combined or local Xsuite table with position
        labels and s_rel measured from the entrance. `twiss` also accepts a
        full line Twiss table (with `name`). ``gemitt_x`` and ``gemitt_y``
        are geometric alternatives to ``nemitt_x`` and ``nemitt_y``, converted
        using ``beta_gamma_rel`` (explicit or from the optics metadata).
        Provide only one form per plane. Only normalised emittances are stored:
        when assigning optics at a new energy without new emittances, the
        emittances in the supplied optics (or the stored normalised values if
        absent) take precedence, not the previous geometric emittances.
        """
        if reference_optics is not None:
            if twiss is not None or twiss_upstream is not None or twiss_downstream is not None:
                raise ValueError("Provide either reference_optics or twiss arguments.")
            twiss = reference_optics
        if twiss_upstream is not None or twiss_downstream is not None:
            warn("`twiss_upstream` and `twiss_downstream` are deprecated. Use "
                 "a reference_optics table instead.",
                 FutureWarning, stacklevel=2)
            if twiss is not None or twiss_upstream is None or twiss_downstream is None:
                raise ValueError("Use either `twiss` or both `twiss_upstream` and `twiss_downstream`.")
            twiss = {'upstream': twiss_upstream, 'downstream': twiss_downstream}
        if twiss is None:
            raise ValueError("Need to provide precomputed `twiss`.")
        optics = _select_optics_rows(twiss, name, self.length)
        metadata = optics.keys(exclude_columns=True)
        if beta_gamma_rel is None:
            if 'beta_gamma_rel' not in metadata:
                raise ValueError("Need to provide `beta_gamma_rel`.")
            beta_gamma_rel = optics['beta_gamma_rel']
        if gemitt_x is not None:
            nemitt_x = _normalized_emittance(nemitt_x, gemitt_x, beta_gamma_rel, 'x')
        if gemitt_y is not None:
            nemitt_y = _normalized_emittance(nemitt_y, gemitt_y, beta_gamma_rel, 'y')
        if nemitt_x is None and 'nemitt_x' in metadata:
            nemitt_x = optics['nemitt_x']
        if nemitt_y is None and 'nemitt_y' in metadata:
            nemitt_y = optics['nemitt_y']
        if nemitt_x is None:
            nemitt_x = self.reference_optics.nemitt_x
        if nemitt_y is None:
            nemitt_y = self.reference_optics.nemitt_y
        if nemitt_x is None or nemitt_y is None:
            raise ValueError("Need to provide `nemitt_x` and `nemitt_y`.")
        nemitt_x = _validate_reference_emittance(nemitt_x, 'x')
        nemitt_y = _validate_reference_emittance(nemitt_y, 'y')
        if beta_gamma_rel is None or not np.isfinite(beta_gamma_rel) or beta_gamma_rel <= 0:
            raise ValueError("Need a finite positive `beta_gamma_rel`.")
        # Install the new optics and emittances together; do not move the jaws
        # using the previous Twiss table while assigning the new one.
        optics._set_metadata(beta_gamma_rel=float(beta_gamma_rel),
                             nemitt_x=nemitt_x, nemitt_y=nemitt_y)
        self._optics = optics
        self._apply_optics()

    def set_reference_emittance(self, *, nemitt_x=_UNSET, nemitt_y=_UNSET,
                               gemitt_x=_UNSET, gemitt_y=_UNSET):
        """Set reference normalised emittances and reapply the current optics.

        Geometric ``gemitt_x``/``gemitt_y`` can be supplied instead of the
        corresponding normalized input when the reference optics include
        ``beta_gamma_rel``. Explicit None clears either form.
        Omitted planes are unchanged; None clears a plane. No line or Twiss
        calculation is needed. Without optics rows only metadata is updated.
        """
        if gemitt_x is not _UNSET or gemitt_y is not _UNSET:
            if gemitt_x is not _UNSET and nemitt_x is not _UNSET:
                raise ValueError('Cannot provide both nemitt_x and gemitt_x.')
            if gemitt_y is not _UNSET and nemitt_y is not _UNSET:
                raise ValueError('Cannot provide both nemitt_y and gemitt_y.')
            bg = self.reference_optics.beta_gamma_rel
            if gemitt_x is not _UNSET:
                nemitt_x = _normalized_emittance(None, gemitt_x, bg, 'x')
            if gemitt_y is not _UNSET:
                nemitt_y = _normalized_emittance(None, gemitt_y, bg, 'y')
        if nemitt_x is _UNSET and nemitt_y is _UNSET:
            return
        ref = self.reference_optics
        ex = ref.nemitt_x if nemitt_x is _UNSET else _validate_reference_emittance(nemitt_x, 'x')
        ey = ref.nemitt_y if nemitt_y is _UNSET else _validate_reference_emittance(nemitt_y, 'y')
        ref._set_metadata(nemitt_x=ex, nemitt_y=ey)
        self._apply_optics()

    def _set_legacy_emittance(self, val):
        ex, ey = _split_legacy_emittance(val)
        self.set_reference_emittance(nemitt_x=ex, nemitt_y=ey)

    # Private compatibility aliases for existing low-level Python callers.
    # They do not store separate state (zero remains the old unset sentinel).
    @property
    def _nemitt_x(self):
        return self.reference_optics.nemitt_x or 0.

    @_nemitt_x.setter
    def _nemitt_x(self, val):
        self.set_reference_emittance(nemitt_x=None if val == 0 else val)

    @property
    def _nemitt_y(self):
        return self.reference_optics.nemitt_y or 0.

    @_nemitt_y.setter
    def _nemitt_y(self, val):
        self.set_reference_emittance(nemitt_y=None if val == 0 else val)

    @property
    def nemitt_x(self):
        warn("`nemitt_x` is deprecated on elements. Use reference_optics.nemitt_x.",
             FutureWarning, stacklevel=2)
        return self.reference_optics.nemitt_x

    @nemitt_x.setter
    def nemitt_x(self, val):
        warn("`nemitt_x` is deprecated on elements. Use set_reference_emittance().",
             FutureWarning, stacklevel=2)
        self.set_reference_emittance(nemitt_x=val)

    @property
    def nemitt_y(self):
        warn("`nemitt_y` is deprecated on elements. Use reference_optics.nemitt_y.",
             FutureWarning, stacklevel=2)
        return self.reference_optics.nemitt_y

    @nemitt_y.setter
    def nemitt_y(self, val):
        warn("`nemitt_y` is deprecated on elements. Use set_reference_emittance().",
             FutureWarning, stacklevel=2)
        self.set_reference_emittance(nemitt_y=val)

    @property
    def gemitt_x(self):
        warn("`gemitt_x` is deprecated on elements. Use reference_optics.gemitt_x.",
             FutureWarning, stacklevel=2)
        if self.optics_ready():
            return self.reference_optics.gemitt_x

    @property
    def gemitt_y(self):
        warn("`gemitt_y` is deprecated on elements. Use reference_optics.gemitt_y.",
             FutureWarning, stacklevel=2)
        if self.optics_ready():
            return self.reference_optics.gemitt_y

    @property
    def emittance(self):
        warn("`emittance` is deprecated on elements. Use reference_optics.nemitt_x "
             "and reference_optics.nemitt_y.", FutureWarning, stacklevel=2)
        ex = self.reference_optics.nemitt_x
        ey = self.reference_optics.nemitt_y
        if ex is not None and ey is not None:
            return ex if np.isclose(ex, ey) else [ex, ey]

    @emittance.setter
    def emittance(self, val):
        warn("`emittance` is deprecated on elements. Use set_reference_emittance().",
             FutureWarning, stacklevel=2)
        self._set_legacy_emittance(val)

    @property
    def sigma(self):
        if self.optics_ready():
            betx = self.reference_optics['betx', self.align]
            bety = self.reference_optics['bety', self.align]
            ref = self.reference_optics
            sigma_x = np.sqrt(betx*ref.nemitt_x/ref.beta_gamma_rel)
            sigma_y = np.sqrt(bety*ref.nemitt_y/ref.beta_gamma_rel)
            if hasattr(self, '_cos_zL'):
                sigma_L = np.sqrt((sigma_x*self._cos_zL)**2 + (sigma_y*self._sin_zL)**2)
                sigma_R = np.sqrt((sigma_x*self._cos_zR)**2 + (sigma_y*self._sin_zR)**2)
                return [sigma_L, sigma_R], [sigma_x, sigma_y]
            else:  # crystal
                sigma = np.sqrt((sigma_x*self._cos_z)**2 + (sigma_y*self._sin_z)**2)
                return sigma, [sigma_x, sigma_y]

    @property
    def co(self):
        if self.optics_ready():
            x = self.reference_optics['x', self.align]
            y = self.reference_optics['y', self.align]
            if hasattr(self, '_cos_zL'):
                co_L = x*self._cos_zL + y*self._sin_zL
                co_R = x*self._cos_zR + y*self._sin_zR
                return [co_L, co_R], [x, y]
            else:  # crystal
                co = x*self._cos_z + y*self._sin_z
                return co, [x, y]

    @property
    def divergence(self):
        if self.optics_ready():
            alfx = self.reference_optics['alfx', self.align]
            alfy = self.reference_optics['alfy', self.align]
            betx = self.reference_optics['betx', self.align]
            bety = self.reference_optics['bety', self.align]
            divx = -np.sqrt(self.reference_optics.gemitt_x/betx)*alfx
            divy = -np.sqrt(self.reference_optics.gemitt_y/bety)*alfy
            if hasattr(self, '_cos_zL'):
                if self.side != 'right':
                    return divx if abs(self.angle_L_rad) < np.deg2rad(1e-6) else divy
                else:
                    return divx if abs(self.angle_R_rad) < np.deg2rad(1e-6) else divy
            else:
                return divx if abs(self.angle_rad) < np.deg2rad(1e-6) else divy

    @property
    def align(self):
        return self._align

    @align.setter
    def align(self, val):
        if val.lower() not in ['up', 'down','upstream', 'downstream']:
            raise ValueError(f"The attribute `align` can only be 'up', "
                           + f"'down', 'upstream', or 'downstream', but got "
                           + f"{val}.")
        if val.lower() == 'up':
            val = 'upstream'
        elif val.lower() == 'down':
            val = 'downstream'
        self._align = val.lower()
        self._apply_optics()


    # Gap attributes
    # ==============

    @property
    def gap(self):
        if self.gap_L is None and self.gap_R is None:
            return None
        elif self.gap_R is not None and self.gap_L == -self.gap_R:
            return self.gap_L
        else:
            return [self.gap_L, self.gap_R]

    @gap.setter
    def gap(self, val):
        if not hasattr(val, '__iter__') or len(val) == 1:
            val = val[0] if hasattr(val, '__iter__') else val
            if self.side == 'left':
                self.gap_L = val
            elif self.side == 'right':
                # self.gap_R = -val if val is not None else None
                self.gap_R = val
            else:
                self.gap_L = val
                self.gap_R = -val if val is not None else None
            return
        elif len(val) == 2:
            if not hasattr(val[0], '__iter__') \
            and not hasattr(val[1], '__iter__'):
                if val[0] is not None and val[1] is not None:
                    if val[0] <= val[1]:
                        raise ValueError(f"The attribute `gap_L` should be larger "
                                       + f"than `gap_R` but got {val}.")
                self.gap_L = val[0]
                self.gap_R = val[1]
                return
        # If we got here, val is incompatible
        raise ValueError(f"The attribute `gap` should be of the form `gap` or "
                       + f"`[gap_L, gap_R]`, but got {val}.")

    @property
    def gap_L(self):
        if self.side != 'right':
            if self.optics_ready() and self.jaw_L is not None:
                return round((self.jaw_L - self.co[0][0])/self.sigma[0][0], 6)
            elif self._gap_L_set_manually():
                return self._gap_L

    @gap_L.setter
    def gap_L(self, val):
        if val is None:
            val = OPEN_GAP
            self.jaw_L = None
        elif val <= 0:
            raise ValueError(f"The field `gap_L` should be positive, but got {val}.")
        self._gap_L = val
        self._apply_optics(only_L=True)

    @property
    def gap_R(self):
        if self.side != 'left':
            if self.optics_ready() and self.jaw_R is not None:
                return round((self.jaw_R - self.co[0][1])/self.sigma[0][1], 6)
            elif self._gap_R_set_manually():
                return self._gap_R

    @gap_R.setter
    def gap_R(self, val):
        if val is None:
            val = -OPEN_GAP
            self.jaw_R = None
        elif val >= 0:
            raise ValueError(f"The field `gap_R` should be negative, but got {val}.")
        self._gap_R = val
        self._apply_optics(only_R=True)

    @property
    def gap_LU(self):
        if self.gap_L is not None and self.optics_ready():
            return round(self._gap_L - self._sin_yL * self.length / 2. / self.sigma[0][0], 6)

    @property
    def gap_LD(self):
        if self.gap_L is not None and self.optics_ready():
            return round(self._gap_L + self._sin_yL * self.length / 2. / self.sigma[0][0], 6)

    @property
    def gap_RU(self):
        if self.gap_R is not None and self.optics_ready():
            return round(self._gap_R - self._sin_yR * self.length / 2. / self.sigma[0][1], 6)

    @property
    def gap_RD(self):
        if self.gap_R is not None and self.optics_ready():
            return round(self._gap_R + self._sin_yR * self.length / 2. / self.sigma[0][1], 6)

    def _gap_L_set_manually(self):
        return not np.isclose(self._gap_L, OPEN_GAP)

    def _gap_R_set_manually(self):
        return not np.isclose(self._gap_R, -OPEN_GAP)

    def _apply_optics(self, only_L=False, only_R=False):
        if self.optics_ready():
            # Only if we have set a value for the gap manually, this needs to be updated
            if self._gap_L_set_manually() and not only_R:
                self.jaw_L = self._gap_L * self.sigma[0][0] + self.co[0][0]
            if self._gap_R_set_manually() and not only_L:
                self.jaw_R = self._gap_R * self.sigma[0][1] + self.co[0][1]


    # Other attributes
    # ================

    @property
    def side(self):
        if self._side == 0:
            return 'both'
        elif self._side == 1:
            return 'left'
        elif self._side == -1:
            return 'right'

    @side.setter
    def side(self, val):
        if isinstance(val, str):
            if val.lower() == 'both' or val == '+-' or val == '-+':
                self._side = 0
                return
            elif val.lower() == 'left' or val.lower() == 'l' or val == '+':
                self._side = 1
                self.gap_R = None
                return
            elif val.lower() == 'right' or val.lower() == 'r' or val == '-':
                self._side = -1
                self.gap_L = None
                return
        raise ValueError(f"Unkown setting {val} for 'side'! Choose from "
                       + f"('left', 'L', '+'), ('right', 'R', '-'), or ('both', '+-').")

    @property
    def active_length(self):
        raise ValueError("`active_length`is deprecated. Please use `length`.")

    @property
    def inactive_front(self):
        raise ValueError("`inactive_front`is deprecated. Collimators now only "
                       + "contain their active length (implemented as `length`).")

    @property
    def inactive_back(self):
        raise ValueError("`inactive_back`is deprecated. Collimators now only "
                       + "contain their active length (implemented as `length`).")


    # Methods
    # =======

    def generate_pencil(self, num_particles, *, side='+-', pencil_spread=1e-6,
                        impact_parameter=0, sigma_z=7.61e-2, twiss=None, longitudinal=None,
                        longitudinal_betatron_cut=None, tw=None, **kwargs):
        warn("Element.generate_pencil() is deprecated and will be removed in a future release. "
             "Use line.xcoll.collimators.generate_pencil(name, ...) instead.",
             FutureWarning, stacklevel=2)
        if not hasattr(self, '_line') or not hasattr(self, '_name'):
            raise ValueError("Collimator is missing a pointer to the line. Use "
                             "line.xcoll.collimators.generate_pencil(name, ...) instead.")
        return self._line.xcoll.collimators.generate_pencil(self._name, num_particles,
                        side=side, pencil_spread=pencil_spread, tw=tw,
                        impact_parameter=impact_parameter, sigma_z=sigma_z, twiss=twiss,
                        longitudinal=longitudinal, longitudinal_betatron_cut=longitudinal_betatron_cut,
                        **kwargs)

    def generate_delta(self, *, plane, position_mm,
                       nemitt_x=None, nemitt_y=None, gemitt_x=None, gemitt_y=None,
                       betatron_cut=0, match_at_front=True, twiss=None):
        warn("Element.generate_delta() is deprecated and will be removed in a future release. "
             "Use line.xcoll.collimators.generate_delta(name, ...) instead.",
             FutureWarning, stacklevel=2)
        if not hasattr(self, '_line') or not hasattr(self, '_name'):
            raise ValueError("Collimator is missing a pointer to the line. Use "
                             "line.xcoll.collimators.generate_delta(name, ...) instead.")
        return self._line.xcoll.collimators.generate_delta(self._name, plane=plane,
                        position_mm=position_mm, nemitt_x=nemitt_x, nemitt_y=nemitt_y,
                        gemitt_x=gemitt_x, gemitt_y=gemitt_y, twiss=twiss,
                        betatron_cut=betatron_cut, match_at_front=match_at_front)

    def _verify_consistency(self):
        BaseBlock._verify_consistency(self)
        # Verify angles
        if abs(self.angle_L_rad - self.angle_R_rad) >= np.pi/2:
            raise ValueError("Angles of both jaws differ more than 90 degrees!")
        ang = abs(np.arccos(self._cos_zL))
        ang = np.pi - ang if ang > np.pi/2 else ang
        assert np.isclose(ang, abs(np.arcsin(self._sin_zL)))
        ang = abs(np.arccos(self._cos_zR))
        ang = np.pi - ang if ang > np.pi/2 else ang
        assert np.isclose(ang, abs(np.arcsin(self._sin_zR)))
        if np.isclose(self.angle_L_rad, self.angle_R_rad, atol=np.deg2rad(1e-8)):
            assert self._jaws_parallel == True
            assert np.isclose(self._sin_zL, self._sin_zR)
            assert np.isclose(self._cos_zL, self._cos_zR)
            assert np.isclose(self._sin_zDiff, 0.)
            assert np.isclose(self._cos_zDiff, 1.)
        else:
            assert self._jaws_parallel == False
            assert np.isclose(self._sin_zDiff, self._cos_zL*self._sin_zR - self._sin_zL*self._cos_zR)
            assert np.isclose(self._cos_zDiff, self._cos_zL*self._cos_zR + self._sin_zL*self._sin_zR)
        if self.side != 'right':
            ang = abs(np.arccos(self._cos_yL))
            ang = np.pi - ang if ang > np.pi/2 else ang
            assert np.isclose(ang, abs(np.arcsin(self._sin_yL)))
            assert np.isclose(self._sin_yL/self._cos_yL, self._tan_yL)
        if self.side != 'left':
            ang = abs(np.arccos(self._cos_yR))
            ang = np.pi - ang if ang > np.pi/2 else ang
            assert np.isclose(ang, abs(np.arcsin(self._sin_yR)))
            assert np.isclose(self._sin_yR/self._cos_yR, self._tan_yR)

        # Verify bools
        if '_side' in self._xofields:  # Not the case e.g. for FlukaCollimator
            assert self._side in [-1, 0, 1]
        assert isinstance(self._jaws_parallel, bool) or self._jaws_parallel in [0, 1]

    def jaw_func(self, pos):
        positions = ['LU', 'RU', 'LD', 'RD']
        if pos[0] == 'L': 
            other_pos = 'R' 
        else: 
            other_pos = 'L'
        point_x = ((getattr(self, 'jaw_' + pos[0]) * getattr(self, 'cos_z' + pos[0]) 
                    + getattr(self, 'jaw_' + other_pos) * getattr(self, 'cos_z' + other_pos))/2)
        point_y = ((getattr(self, 'jaw_' + pos[0]) * getattr(self, 'sin_z' + pos[0]) 
                    + getattr(self, 'jaw_' + other_pos) * getattr(self, 'sin_z' + other_pos))/2)
        if not pos in positions:
            raise ValueError(f"Parameter {pos} needs to be one of {positions}!")
        sinz    = getattr(self, 'sin_z' + pos[0])
        cosz    = getattr(self, 'cos_z' + pos[0])
        # Shift to the jaw, whose location is given as the shortest distance:
        point_x += getattr(self, 'jaw_' + pos) * cosz
        point_y += getattr(self, 'jaw_' + pos) * sinz
        return lambda t: (point_x - t*sinz, point_y + t*cosz)


class BaseCrystal(BaseBlock):
    _xofields = {**BaseBlock._xofields,
        # Collimator angle
        '_sin_z':             xo.Float64,
        '_cos_z':             xo.Float64,
        # Jaw corners (this is the x-coordinate in the rotated frame)
        '_jaw_U':             xo.Float64,
        # Tilts (not superfluous)
        '_sin_y':             xo.Float64,
        '_cos_y':             xo.Float64,
        '_tan_y':             xo.Float64,
        # Other
        '_side':              xo.Int8,
        # Crystal specific
        '_bending_radius':    xo.Float64,
        '_bending_angle':     xo.Float64,
        '_width':             xo.Float64,
        '_height':            xo.Float64
        # 'thick':              xo.Float64
    }


    isthick = True
    needs_rng = False
    allow_track = False
    allow_double_sided = False
    behaves_like_drift = True
    allow_rot_and_shift = False
    allow_loss_refinement = True
    skip_in_loss_location_refinement = True

    _depends_on = [BaseCollimator]

    _noexpr_fields    = {'align', 'side', 'name'}
    _skip_in_to_dict  = [*BaseBlock._skip_in_to_dict, *[f for f in _xofields if f.startswith('_')]]
    _store_in_to_dict = [*BaseBlock._store_in_to_dict, 'angle_deg', 'jaw', 'tilt_rad', 'gap', 'side', 'align',
                         'width', 'height', 'bending_radius', 'bending_angle']
    _internal_record_class = BaseBlock._internal_record_class
    _allowed_fields_when_frozen = BaseBlock._allowed_fields_when_frozen

    # This is an abstract class and cannot be instantiated
    def __new__(cls, *args, **kwargs):
        if cls is BaseCrystal:
            raise Exception("Abstract class `BaseCrystal` cannot be instantiated!")
        instance = super().__new__(cls)
        return instance

    @classmethod
    def from_dict(cls, dct, **kwargs):
        dct = _deserialise_angular_kwargs(dct)
        # Older (and current) crystal dictionaries contain both representations
        # of the same bending geometry. Keep the constructor strict, but accept
        # redundant, consistent values when deserialising.
        radius = dct.get('bending_radius')
        angle = dct.get('bending_angle')
        if radius is not None and angle is not None:
            length = dct.get('length', 0.)
            if (radius == 0 or abs(angle) > np.pi/2
                    or not np.isclose(length/radius, np.sin(angle),
                                      rtol=1e-9, atol=1e-12)):
                raise ValueError("Inconsistent bending_radius and bending_angle in crystal dictionary.")
            dct = dct.copy()
            dct.pop('bending_angle')
        return super().from_dict(dct, **kwargs)

    def __init__(self, **kwargs):
        to_assign = {}
        reference_emittances = None
        if '_xobject' not in kwargs:
            reference_emittances = _pop_reference_emittances(kwargs)
            kwargs = _normalise_angular_kwargs(kwargs)
            # Set side
            to_assign['side'] = kwargs.pop('side', 'left')

            # Set angle
            to_assign['angle_rad'] = kwargs.pop('angle_rad', 0)

            # We do not allow any combination of jaw_ and gap_ attributes
            # (except when jaw=..., gap=None or jaw=None, gap=... is used, as this is how the colldb installs it)
            kwargs = {kk: vv for kk, vv in kwargs.items() if not vv is None}


            # Set jaw
            if 'jaw' in kwargs:
                for key in ['jaw_U', 'jaw_D', 'gap']:
                    if key in kwargs:
                        raise ValueError(f"Cannot use both `jaw` and `{key}`!")
                to_assign['jaw'] = kwargs.pop('jaw')
            elif 'jaw_D' in kwargs:
                for key in ['tilt_rad', 'gap']:
                    if key in kwargs:
                        raise ValueError(f"Cannot use both `jaw_D` with `{key}`!")
                if not 'jaw_U' in kwargs:
                    raise ValueError("Need to provide `jaw_U` when setting `jaw_D`!")
                to_assign['jaw_U'] = kwargs.pop('jaw_U')
                to_assign['jaw_D'] = kwargs.pop('jaw_D')
            elif 'jaw_U' in kwargs:
                if 'gap' in kwargs:
                    raise ValueError(f"Cannot use both `jaw_U` and `gap`!")
                to_assign['jaw_U'] = kwargs.pop('jaw_U')
            # TODO: correct sign if right-sided
            kwargs.setdefault('_jaw_U', OPEN_JAW)

            # Set gap
            if 'gap' in kwargs:
                for key in ['jaw', 'jaw_U', 'jaw_D']:
                    if key in kwargs:
                        raise ValueError(f"Cannot use both `gap` and `{key}`!")
                to_assign['gap'] = kwargs.pop('gap')
            # TODO: correct sign if right-sided
            kwargs.setdefault('_gap', OPEN_GAP)

            # Set tilt
            if 'tilt_rad' in kwargs:
                to_assign['tilt_rad'] = kwargs.pop('tilt_rad')

            # Set others
            to_assign['align'] = kwargs.pop('align', 'upstream')
            kwargs.setdefault('active', True)
            kwargs.setdefault('_sin_y', 0)
            kwargs.setdefault('_cos_y', 1)

            # Set crystal specific
            if 'bending_angle' in kwargs:
                if 'bending_radius' in kwargs:
                    raise ValueError("Need to choose between 'bending_radius' and 'bending_angle'!")
                to_assign['bending_angle'] = kwargs.pop('bending_angle')
            else:
                to_assign['bending_radius'] = kwargs.pop('bending_radius', 1)
            to_assign['width'] = kwargs.pop('width', 1)
            to_assign['height'] = kwargs.pop('height', 1)

        super().__init__(**kwargs)
        # Careful: non-xofields are not passed correctly between copy's / to_dict. This messes with flags etc..
        # We also have to manually initialise them for xobject generation
        self._align = 'upstream'
        self._gap = OPEN_GAP
        if not hasattr(self, '_optics'):
            self._optics = _empty_reference_optics()
        for key, val in to_assign.items():
            setattr(self, key, val)
        if reference_emittances is not None:
            ex, ey = reference_emittances
            self.set_reference_emittance(nemitt_x=ex, nemitt_y=ey)
        if self.side == 'right':
            if np.isclose(self._jaw_U, OPEN_JAW):
                self._jaw_U *= -1
            if np.isclose(self._gap, OPEN_GAP):
                self._gap *= -1
        BaseCrystal._verify_consistency(self)


    # Main crystal angle
    # ==================

    @property
    def angle_rad(self):
        return np.arctan2(self._sin_z, self._cos_z)

    @angle_rad.setter
    def angle_rad(self, val):
        self._sin_z = np.sin(val)
        self._cos_z = np.cos(val)
        self._apply_optics()

    @property
    def angle_deg(self):
        return round(np.rad2deg(self.angle_rad), 10)

    @angle_deg.setter
    def angle_deg(self, val):
        self.angle_rad = np.deg2rad(val)

    @property
    def angle(self):
        _warn_legacy_angular('angle')
        return self.angle_deg

    @angle.setter
    def angle(self, val):
        _warn_legacy_angular('angle')
        self.angle_deg = val


    # Jaw attributes
    # ==============

    @property
    def jaw(self):
        return self.jaw_U

    @jaw.setter
    def jaw(self, val):
        if val is None:
            if self.side == 'left':
                val = OPEN_JAW
            elif self.side == 'right':
                val = -OPEN_JAW
            else:
                raise ValueError("Cannot determine side. Something is wrong with the collimator!")
        self.jaw_U = val

    @property
    def jaw_U(self):
        if not np.isclose(abs(self._jaw_U), OPEN_JAW, atol=1.e-10):  # open position
            return self._jaw_U

    @jaw_U.setter
    def jaw_U(self, val):
        if val is None:
            raise ValueError("Cannot set corner to None! Use open_jaws() or set jaw to None.")
        self._jaw_U = val
        self._update_gaps()

    @property
    def jaw_D(self):
        if not np.isclose(abs(self._jaw_U), OPEN_JAW, atol=1.e-10):  # open position
            length = self.length
            if (self.side == 'left' and self.bending_radius < 0) \
            or (self.side == 'right' and self.bending_radius > 0):
                # Correction for inner corner point
                length -= self.width*np.sin(abs(self._bending_angle))
            shift = np.tan(self._bending_angle/2)*self._cos_y + self._sin_y
            return self._jaw_U + length*shift

    @jaw_D.setter
    def jaw_D(self, val):
        if val is None:
            self.tilt_rad = 0
        else:
            shift = (val - self._jaw_U )/self.length * np.cos(self._bending_angle/2)
            self._sin_y  = shift*np.cos(self._bending_angle/2)
            self._sin_y -= np.sin(self._bending_angle/2)*np.sqrt(1 - shift**2)
            self._cos_y  = np.sqrt(1 - self._sin_y**2)
            self._tan_y = self._sin_y / self._cos_y
        self._update_gaps()

    def open_jaws(self, keep_tilts=False):
        self.jaw = None
        if not keep_tilts:
            self.tilt_rad = 0

    def _update_gaps(self):
        # If we had set a value for the gap manually, this needs to be updated
        # as well after setting the jaw
        if self._gap_set_manually():
            self._gap = self.gap


    # Tilt attributes
    # ===============

    # Tilts are in radians.

    @property
    def tilt_rad(self):
        return round(np.arctan2(self._sin_y, self._cos_y), 10)

    @tilt_rad.setter   # This assumes jaw_U remains fixed (hence jaw_D changes)
    def tilt_rad(self, val):
        if self.side == 'left':
            if val < min(0, self.bending_angle/2):
                print("Warning: Setting a negative tilt does not preserve the hierarchy, as the "
                    + "crystal tightens towards the beam.")
        elif self.side == 'right':
            if val > min(0, -self.bending_angle/2):
                print("Warning: Setting a positive tilt does not preserve the hierarchy, as the "
                    + "crystal tightens towards the beam.")
        if val > np.pi/2 or val < -np.pi/2:
            raise ValueError("Tilts larger than 90 degrees are not supported.")
        self._sin_y = np.sin(val)
        self._cos_y = np.cos(val)
        self._tan_y = np.tan(val)

    @property
    def tilt_deg(self):
        return np.rad2deg(self.tilt_rad)

    @tilt_deg.setter
    def tilt_deg(self, val):
        self.tilt_rad = np.deg2rad(val)

    @property
    def tilt(self):
        _warn_legacy_angular('tilt')
        return self.tilt_rad

    @tilt.setter
    def tilt(self, val):
        _warn_legacy_angular('tilt')
        self.tilt_rad = val


    # Optics
    # ======

    @property
    def optics(self):
        # Legacy callers expect None until longitudinal optics are assigned.
        ref = self.reference_optics
        return ref if len(ref) else None

    @property
    def reference_optics(self):
        return self._optics

    def optics_ready(self):
        return BaseCollimator.optics_ready(self)

    assign_optics = BaseCollimator.assign_optics

    set_reference_emittance = BaseCollimator.set_reference_emittance
    _set_legacy_emittance = BaseCollimator._set_legacy_emittance
    _nemitt_x = BaseCollimator._nemitt_x
    _nemitt_y = BaseCollimator._nemitt_y
    nemitt_x = BaseCollimator.nemitt_x
    nemitt_y = BaseCollimator.nemitt_y
    gemitt_x = BaseCollimator.gemitt_x
    gemitt_y = BaseCollimator.gemitt_y
    emittance = BaseCollimator.emittance

    @property
    def sigma(self):
        return BaseCollimator.sigma.fget(self)

    @property
    def co(self):
        return BaseCollimator.co.fget(self)

    @property
    def divergence(self):
        return BaseCollimator.divergence.fget(self)

    @property
    def align(self):
        return BaseCollimator.align.fget(self)

    @align.setter
    def align(self, val):
        if val != 'upstream':
            raise NotImplementedError("Crystals cannot be aligned to the downstream optics!")
        BaseCollimator.align.fset(self, val)

    def align_to_beam_divergence(self):
        if not self.optics_ready():
            raise ValueError("Optics not assigned! Cannot align to beam divergence.")
        if self.gap is None:
            raise ValueError("Need to set `gap` to align to beam divergence.")
        self.tilt_rad = self.divergence * self.gap


    # Gap attributes
    # ==============

    @property
    def gap(self):
        if self.optics_ready() and self.jaw_U is not None:
            return round((self.jaw_U - self.co[0])/self.sigma[0], 6)
        elif not self._gap_set_manually():
            return None
        else:
            return self._gap

    # Gap is always positive, irrespective of the side
    @gap.setter
    def gap(self, val):
        if val is None:
            val = OPEN_GAP
            self.jaw = None
        if hasattr(val, '__iter__'):
            raise ValueError("The attribute `gap` should be a single value, not a list.")
        if val <= 0:
            raise ValueError(f"The field `gap` should be positive, but got {val}.")
        self._gap = val
        self._apply_optics()

    def _gap_set_manually(self):
        return not np.isclose(self._gap, OPEN_GAP)

    def _apply_optics(self):
        if self.optics_ready():
            # Only if we have set a value for the gap manually, this needs to be updated
            if self._gap_set_manually():
                self.jaw_U = self._gap * self.sigma[0] + self.co[0]


    # Other attributes
    # ================

    @property
    def bending_radius(self):
        return self._bending_radius

    @bending_radius.setter
    def bending_radius(self, bending_radius):
        bending_angle = np.arcsin(self.length/bending_radius)
        if abs(bending_angle) > np.pi/2:
            raise ValueError("Bending angle cannot be larger than 90 degrees!")
        self._bending_radius = bending_radius
        self._bending_angle = bending_angle

    @property
    def bending_angle(self):
        return self._bending_angle

    @bending_angle.setter
    def bending_angle(self, bending_angle):
        if abs(bending_angle) > np.pi/2:
            raise ValueError("Bending angle cannot be larger than 90 degrees!")
        self._bending_angle = bending_angle
        self._bending_radius = self.length / np.sin(bending_angle)

    @property
    def width(self):
        return self._width

    @width.setter
    def width(self, val):
        if val <= 0:
            raise ValueError(f"The field `width` should be positive, but got {val}.")
        self._width = val

    @property
    def height(self):
        return self._height

    @height.setter
    def height(self, val):
        if val <= 0:
            raise ValueError(f"The field `height` should be positive, but got {val}.")
        self._height = val

    @property
    def side(self):
        return BaseCollimator.side.fget(self)

    @side.setter
    def side(self, val):
        BaseCollimator.side.fset(self, val)
        if self._side == 0:
            raise ValueError("Crystal cannot be two-sided! Please set `side` "
                           + "to 'left' or 'right'.")


    # Methods
    # =======

    generate_pencil = BaseCollimator.generate_pencil

    def _verify_consistency(self):
        BaseBlock._verify_consistency(self)
        # Verify angles
        ang = abs(np.arccos(self._cos_z))
        ang = np.pi - ang if ang > np.pi/2 else ang
        assert np.isclose(ang, abs(np.arcsin(self._sin_z)))
        ang = abs(np.arccos(self._cos_y))
        ang = np.pi - ang if ang > np.pi/2 else ang
        assert np.isclose(ang, abs(np.arcsin(self._sin_y)))
        assert np.isclose(self._sin_y/self._cos_y, self._tan_y)
        # Verify bools
        if '_side' in self._xofields:
            assert self._side in [-1, 0, 1]
        # Crystal specific
        if '_bending_radius' in self._xofields and '_bending_angle' in self._xofields:
            assert isinstance(self._bending_radius, float) and not np.isclose(self._bending_radius, 0)
            assert isinstance(self._bending_angle, float) and abs(self._bending_angle) <= np.pi/2
            assert np.isclose(self._bending_angle, np.arcsin(self.length/self._bending_radius))

