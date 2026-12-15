# copyright ############################### #
# This file is part of the Xcoll Package.   #
#                                           #
# ######################################### #

import warnings
from contextlib import contextmanager
from numbers import Number

import numpy as np

import xobjects as xo
import xtrack as xt

from .base import BaseBlock, BaseCollimator, BaseCrystal
from ..scattering_routines.bdsim import BdsimEngine, track_pre, track_core, track_post
from ..materials import _DEFAULT_MATERIAL, _resolve_material


def _warn_no_interaction_record():
    # TODO: log impacts (and exits/scatterings) for BDSIM elements. Geant4 does this in
    #     a C kernel (geant4_collimator.h) that checks which particles hit the jaws.
    # Single call site, such that Python shows the warning only once per session
    warnings.warn("Interaction records (impacts, exits, scatterings) are not yet "
                  "supported for BDSIM elements: nothing will be logged for them.",
                  UserWarning)


# Fields that every BDSIM element needs, on top of those of its xcoll base class
_bdsim_xofields = {
    'geant4_id':    xo.String,
    'length_front': xo.Float64,   # Hard-coded to correct 250nm margin in BDSIM
    'length_back':  xo.Float64,
}

# Half-width (in m) of the BDSIM container. Used for elements that are not
# limited transversely by themselves.
_DEFAULT_HORIZONTAL_WIDTH = 2.0


class _BdsimMixin:
    """Engine plumbing shared by all BDSIM elements.

    A concrete element class combines this mixin with an xcoll base class
    (BaseBlock, BaseCollimator, BaseCrystal) and implements:

    - `_to_bdsim_element()`: describe the `bdsim.Element` that is installed in BDSIM,
      as an `ElementSpec` (built with `_new_bdsim_element`, filled with `set_value`)
    - `_should_track()` (optional): whether particles need to be sent to BDSIM,
      or whether the element can just be drifted (e.g. a fully open collimator)
    - `_bdsim_header()` (optional): parameters stored in the BDSIM input file
      header, to verify consistency when an existing input file is reused
    """

    isthick = True
    allow_track = True
    iscollective = True
    behaves_like_drift = True
    allow_rot_and_shift = False
    allow_loss_refinement = True
    skip_in_loss_location_refinement = True
    allow_no_prebuilt_kernel = True

    # Whether this element type carries an xcoll material
    _has_material = True

    def __new__(cls, *args, **kwargs):
        with cls._in_constructor():
            self = super().__new__(cls, *args, **kwargs)
        return self

    def __init__(self, **kwargs):
        import xcoll as xc
        with self.__class__._in_constructor(self):
            to_assign = {}
            if '_xobject' not in kwargs:
                kwargs.setdefault('geant4_id', ''.ljust(16))
                to_assign['name'] = kwargs.pop('name', None) or xc.bdsim.engine._get_new_element_name()
                if self._has_material:
                    to_assign['material'] = kwargs.pop('material', None)
                    kwargs['_material'] = _DEFAULT_MATERIAL
                to_assign.update(self._pop_extra_kwargs(kwargs))
            super().__init__(**kwargs)
            for key, val in to_assign.items():
                setattr(self, key, val)
            if not hasattr(self, '_equivalent_drift'):
                self._equivalent_drift = xt.Drift(length=self.length)
                self._equivalent_drift.model = 'exact'
            self.length_front = 250e-9
            self.length_back = -250e-9

    def _pop_extra_kwargs(self, kwargs):
        """Pop the class-specific (non-xofield) kwargs; they are assigned after
        the xobject is created."""
        return {}

    # ===============
    # === Material ==
    # ===============

    @property
    def material(self):
        if self._material != _DEFAULT_MATERIAL:
            return self._material

    @material.setter
    def material(self, material):
        material = _resolve_material(material, ref='geant4')
        if self.material != material:
            self._material = material

    # ====================
    # === Engine hooks ===
    # ====================

    def _should_track(self):
        """Whether particles need to be sent to BDSIM for this element."""
        return True

    def _to_bdsim_element(self):
        """Return the `ElementSpec` describing this element in BDSIM."""
        raise NotImplementedError(f"{self.__class__.__name__} does not "
                                  "implement `_to_bdsim_element`!")

    def _bdsim_header(self):
        """Parameters written to (and checked against) the input file header."""
        hdr = {'type': self.__class__.__name__,
               'geant4_id': str(self.geant4_id),
               'length': float(self.length)}
        if self._has_material:
            hdr['material'] = self.material.geant4_name if self.material is not None else None
        return hdr

    def _new_bdsim_element(self, element_type):
        """Helper: an `ElementSpec` with the common fields already set.

        This is plain data, such that it can be sent to the BDSIM process when
        re-entry protection is enabled; `ElementSpec.build()` gives the `bdsim.Element`.
        """
        from ..scattering_routines.bdsim.engine_server import ElementSpec
        g4el = ElementSpec(element_type, f'{self.geant4_id}')
        g4el.set_value('l', float(self.length))
        if self._has_material:
            if self.material is None:
                raise ValueError(f"Material not set for element {self.name}!")
            g4el.set_value('material', self.material.geant4_name)
        return g4el

    # ================
    # === Tracking ===
    # ================

    def enable_scattering(self):
        import xcoll as xc
        xc.bdsim.interface.assert_environment_ready()
        if not xc.bdsim.engine.is_running():
            raise RuntimeError("BDSIM engine is not running.")
        super().enable_scattering()

    def track(self, part):
        if track_pre(self, part):
            if self._record_interactions % 8:
                _warn_no_interaction_record()
            track_core(self, part)
            track_post(self, part)
        else:
            self._drift(part)

    def _drift(self, particles, length=None):
        if length is None:
            length = self.length
        if length != self.length:
            old_length = self._equivalent_drift.length
            self._equivalent_drift.length = length
        self._equivalent_drift.track(particles)
        if length != self.length:
            self._equivalent_drift.length = old_length

    # ===============
    # === Freezing ==
    # ===============

    def __setattr__(self, name, value):
        import xcoll as xc
        if name not in self._allowed_fields_when_frozen \
        and xc.bdsim.engine.is_running():
            # TODO: support updating an element after it has been installed
            raise ValueError(f'Engine is running; {self.__class__.__name__} is frozen.')
        if name in ('record_impacts', 'record_exits', 'record_scatterings') and value is True:
            _warn_no_interaction_record()
        super().__setattr__(name, value)

    @classmethod
    @contextmanager
    def _in_constructor(cls, self=None):
        # Bypass the frozen check while constructing (also when the engine is running)
        original_setattr = cls.__setattr__
        def new_setattr(self, *args, **kwargs):
            return super(_BdsimMixin, self).__setattr__(*args, **kwargs)
        cls.__setattr__ = new_setattr
        if self is not None:
            self._being_constructed_ = True
        try:
            yield
        finally:
            # Reset the flag before restoring the frozen __setattr__, which would
            # refuse it when the engine is running
            if self is not None:
                self._being_constructed_ = False
            cls.__setattr__ = original_setattr

    def _being_constructed(self):
        if hasattr(self, '_being_constructed_'):
            return self._being_constructed_
        else:
            return False


# =========================================================================== #
# Generic element                                                             #
# =========================================================================== #

class BdsimElement(_BdsimMixin, BaseBlock):
    """A generic BDSIM element, built from a BDSIM element type and its parameters.

    Any BDSIM element type that can be built with the `bdsim.Element` interface
    can be used, e.g.

        xc.BdsimElement(length=0.5, bdsim_type='rcol', material='Cu',
                        bdsim_params={'xsize': 0.002, 'ysize': 0.002,
                                      'horizontalWidth': 0.5})

        xc.BdsimElement(length=0.01, bdsim_type='usercomponent',
                        bdsim_params={'userTypeName': 'mycomponent', ...})

    Parameters
    ----------
    length : float
        Length of the element (in m). Passed to BDSIM as `l`.
    bdsim_type : str
        BDSIM element type (case-insensitive name of `bdsim.elementtype.ElementType`,
        e.g. 'rcol', 'ecol', 'target', 'dump', 'shield', 'degrader', 'usercomponent').
    bdsim_params : dict, optional
        BDSIM element parameters, using the BDSIM (GMAD) names and units
        (lengths in m, angles in rad). Values must be str, int, float or bool.
    material : str or Material, optional
        Xcoll material. If given, it is passed to BDSIM as `material` (and the
        Geant4 definition is generated if needed). Alternatively, pass a BDSIM
        material name directly in `bdsim_params`.
    """

    _xofields = BaseBlock._xofields | _bdsim_xofields

    _depends_on = [BaseBlock, BdsimEngine]

    _noexpr_fields         = {*BaseBlock._noexpr_fields, 'material', 'bdsim_type', 'bdsim_params'}
    _skip_in_to_dict       = BaseBlock._skip_in_to_dict
    _store_in_to_dict      = [*BaseBlock._store_in_to_dict, 'material', 'bdsim_type', 'bdsim_params']
    _internal_record_class = BaseBlock._internal_record_class
    _allowed_fields_when_frozen = BaseBlock._allowed_fields_when_frozen

    def _pop_extra_kwargs(self, kwargs):
        if 'bdsim_type' not in kwargs:
            raise ValueError("BdsimElement needs a `bdsim_type`!")
        return {'bdsim_type':   kwargs.pop('bdsim_type'),
                'bdsim_params': kwargs.pop('bdsim_params', {})}

    @property
    def material(self):
        if getattr(self, '_material', _DEFAULT_MATERIAL) != _DEFAULT_MATERIAL:
            return self._material

    @material.setter
    def material(self, material):
        # Material is optional for a generic element
        if material is None:
            self._material = _DEFAULT_MATERIAL
            return
        _BdsimMixin.material.fset(self, material)

    @property
    def bdsim_type(self):
        return self._bdsim_type

    @bdsim_type.setter
    def bdsim_type(self, val):
        if not isinstance(val, str):
            raise ValueError("`bdsim_type` must be a string (BDSIM element type name)!")
        self._bdsim_type = val.lower()

    @property
    def bdsim_params(self):
        return self._bdsim_params

    @bdsim_params.setter
    def bdsim_params(self, val):
        if val is None:
            val = {}
        if not isinstance(val, dict):
            raise ValueError("`bdsim_params` must be a dict!")
        for kk, vv in val.items():
            if not isinstance(kk, str):
                raise ValueError(f"Invalid BDSIM parameter name {kk!r}!")
            if not isinstance(vv, (str, bool, Number)):
                raise ValueError(f"BDSIM parameter {kk} has unsupported type "
                               + f"{type(vv).__name__} (use str, int, float or bool)!")
            if kk == 'l':
                raise ValueError("Set the length with `length`, not with `bdsim_params['l']`!")
            if kk == 'material' and self.material is not None:
                raise ValueError("Material given both as `material` and in `bdsim_params`!")
        self._bdsim_params = dict(val)

    def _new_bdsim_element(self, element_type):
        if self.material is None:
            # Material (if any) comes from bdsim_params
            from ..scattering_routines.bdsim.engine_server import ElementSpec
            g4el = ElementSpec(element_type, f'{self.geant4_id}')
            g4el.set_value('l', float(self.length))
            return g4el
        return super()._new_bdsim_element(element_type)

    def _to_bdsim_element(self):
        g4el = self._new_bdsim_element(self.bdsim_type)
        for kk, vv in self.bdsim_params.items():
            if isinstance(vv, (bool, np.bool_)):
                g4el.set_value(kk, bool(vv))
            elif isinstance(vv, (int, np.integer)):
                g4el.set_value(kk, int(vv))
            elif isinstance(vv, Number):
                g4el.set_value(kk, float(vv))
            else:
                g4el.set_value(kk, str(vv))
        return g4el

    def _bdsim_header(self):
        hdr = super()._bdsim_header()
        hdr['bdsim_type'] = self.bdsim_type
        hdr['bdsim_params'] = {kk: (vv.item() if hasattr(vv, 'item') else vv)
                               for kk, vv in self.bdsim_params.items()}
        return hdr


# =========================================================================== #
# Collimator                                                                  #
# =========================================================================== #

class BdsimCollimator(_BdsimMixin, BaseCollimator):
    """A two-jaw collimator, built in BDSIM as a `jcol`."""

    _xofields = BaseCollimator._xofields | _bdsim_xofields

    _depends_on = [BaseCollimator, BdsimEngine]

    _noexpr_fields         = {*BaseCollimator._noexpr_fields, 'material'}
    _skip_in_to_dict       = BaseCollimator._skip_in_to_dict
    _store_in_to_dict      = [*BaseCollimator._store_in_to_dict, 'material']
    _internal_record_class = BaseCollimator._internal_record_class
    _allowed_fields_when_frozen = BaseCollimator._allowed_fields_when_frozen

    @property
    def angle(self):
        return BaseCollimator.angle.fget(self)

    @angle.setter
    def angle(self, val):
        if hasattr(val, '__iter__') and len(val) == 2 and val[0] != val[1]:
            raise ValueError('The BDSIM scattering engine does not '
                           + 'support unequal jaw rotation angles')
        BaseCollimator.angle.fset(self, val)

    def _should_track(self):
        # A fully open collimator is just a drift
        return bool(self.jaw)

    def _to_bdsim_element(self):
        side = 2 if self._side == -1 else self._side
        jaw_L  =  0.1 if self.jaw_L  is None else self.jaw_L
        jaw_R  = -0.1 if self.jaw_R  is None else self.jaw_R
        tilt_L =  0.0 if self.tilt_L is None else self.tilt_L
        tilt_R =  0.0 if self.tilt_R is None else self.tilt_R
        jaw_L -= 1.e-9  # Correct for 1e-9 shift that is added in BDSIM
        jaw_R += 1.e-9  # Correct for 1e-9 shift that is added in BDSIM
        if jaw_L < jaw_R:
            raise ValueError(f"BdsimCollimator {self.name} has jaw_L < jaw_R: "
                           + f"jaw_L={self.jaw_L}, jaw_R={self.jaw_R}!")
        xOffset = 0
        yOffset = 0
        if jaw_L <= 0:
            xOffset = (jaw_L + jaw_R)/2
            jaw_L -= xOffset
            jaw_R -= xOffset
            xOffset_temp = xOffset*np.cos(np.deg2rad(self.angle_L)) - yOffset*np.sin(np.deg2rad(self.angle_L))
            yOffset = xOffset*np.sin(np.deg2rad(self.angle_L)) + yOffset*np.cos(np.deg2rad(self.angle_L))
            xOffset = xOffset_temp
        if jaw_R >= 0:
            xOffset = (jaw_L + jaw_R)/2
            jaw_L -= xOffset
            jaw_R -= xOffset
            xOffset_temp = xOffset*np.cos(np.deg2rad(self.angle_R)) - yOffset*np.sin(np.deg2rad(self.angle_R))
            yOffset = xOffset*np.sin(np.deg2rad(self.angle_R)) + yOffset*np.cos(np.deg2rad(self.angle_R))
            xOffset = xOffset_temp

        # One-sidedness: the generic path has no buildLeft/buildRight, so an
        # unbuilt jaw is expressed by an aperture > horizontalWidth/2
        horizontal_width = _DEFAULT_HORIZONTAL_WIDTH
        build_left  = side in (0, 1)
        build_right = side in (0, 2)
        xsize_left  =  jaw_L if build_left  else horizontal_width
        xsize_right = -jaw_R if build_right else horizontal_width

        g4el = self._new_bdsim_element('jcol')
        g4el.set_value('xsizeLeft',       xsize_left)
        g4el.set_value('xsizeRight',      xsize_right)
        g4el.set_value('ysize',           0.2)            # half size, m; matches old builder
        g4el.set_value('tilt',            float(np.deg2rad(self.angle)))
        g4el.set_value('offsetX',         float(xOffset))
        g4el.set_value('offsetY',         float(yOffset))
        g4el.set_value('jawTiltLeft',     float(tilt_L))
        g4el.set_value('jawTiltRight',    float(tilt_R))
        g4el.set_value('horizontalWidth', horizontal_width)
        return g4el

    def _bdsim_header(self):
        hdr = super()._bdsim_header()
        hdr.update({
            "angle": np.array(self.angle).tolist(),
            "jaw":   [np.array(self.jaw_L).tolist(), np.array(self.jaw_R).tolist()],
            "tilt":  np.array(self.tilt).tolist(),
        })
        return hdr


# =========================================================================== #
# Crystal                                                                     #
# =========================================================================== #

# Xcoll crystal lattice types and the corresponding crystal planes
_LATTICE_TO_PLANES = {'strip': '(110)', 'quasi-mosaic': '(111)'}


class BdsimCrystal(_BdsimMixin, BaseCrystal):
    """A bent crystal, built in BDSIM as the `crystaldeflector` user component
    (Geant4 G4ChannelingFastSimModel).

    The BDSIM physics list must contain channeling with fast simulation; by
    default the engine selects 'completechannellingfastsimregular' when a
    crystal is present (see `create_bdsim_config_file`). The physics list is
    global, so it also applies to all other BDSIM elements in the line.

    Extra parameters (on top of the xcoll crystal parameters)
    ----------------------------------------------------------
    lattice : str
        'strip' (planes (110)), 'quasi-mosaic' (planes (111)), an explicit
        crystal plane like '(110)', or an axis like '<111>'. Default 'strip'.
        Geant4 has lattice data for Si, Ge and diamond (planes and axes
        (100), (110), (111)) and W (axis <111>) only.
    radiation_model : bool
        Activate the Baier-Katkov radiation model. Default False.
    """

    _xofields = BaseCrystal._xofields | _bdsim_xofields

    _depends_on = [BaseCrystal, BdsimEngine]

    _noexpr_fields         = {*BaseCrystal._noexpr_fields, 'material', 'lattice'}
    _skip_in_to_dict       = BaseCrystal._skip_in_to_dict
    _store_in_to_dict      = [*BaseCrystal._store_in_to_dict, 'material', 'lattice', 'radiation_model']
    _internal_record_class = BaseCrystal._internal_record_class
    _allowed_fields_when_frozen = BaseCrystal._allowed_fields_when_frozen

    def _pop_extra_kwargs(self, kwargs):
        return {'lattice':         kwargs.pop('lattice', 'strip'),
                'radiation_model': kwargs.pop('radiation_model', False)}

    @property
    def lattice(self):
        return self._lattice

    @lattice.setter
    def lattice(self, val):
        if not isinstance(val, str):
            raise ValueError("`lattice` must be a string!")
        if val not in _LATTICE_TO_PLANES \
        and not (val.startswith('(') and val.endswith(')')) \
        and not (val.startswith('<') and val.endswith('>')):
            raise ValueError(f"Invalid lattice {val!r}: use 'strip', 'quasi-mosaic', "
                           + "a crystal plane like '(110)', or an axis like '<111>'.")
        self._lattice = val

    @property
    def radiation_model(self):
        return self._radiation_model

    @radiation_model.setter
    def radiation_model(self, val):
        self._radiation_model = bool(val)

    def _should_track(self):
        return self.jaw is not None

    def _to_bdsim_element(self):
        # --------------------------------------------------------------------
        # Geometry. The crystaldeflector component places a G4Box of
        # (xsize, ysize, materialThickness) at the center of its container,
        # rotated by (axisX, axisY, axisZ) around its own center. We position it
        # with offsetX/offsetY and rotate it into the crystal plane with `tilt`
        # (both applied by the BDSIM link around the component).
        #
        # G4ChannelingFastSimModel only accepts a positive bending angle, and
        # always bends towards the local +x of the crystal box. We therefore
        # work in a "bending frame": the xcoll crystal frame (rotated by
        # `angle`), additionally rotated by 180 degrees for a right-side
        # crystal. In this frame every crystal sits at positive x, at
        # [d, d + width] with d = |jaw_U|, and bends towards +x.
        #
        # TODO: the tilt pivot: xcoll tilts around the upstream inner corner, BDSIM
        #     around the box center. The x-shift of that corner is compensated
        #     below, but its z-shift (width/2*sin(tilt) + box_length/2*(1 - cos(tilt)),
        #     so about width*tilt/2) is not: a tilted crystal starts slightly up- or
        #     downstream of where it is in xcoll. A warning is given below.
        # --------------------------------------------------------------------
        sign   = 1 if self.side == 'left' else -1
        length = float(self.length)
        width  = float(self.width)
        height = float(self.height)
        # Rotating the frame by 180 degrees around z flips the sign of a
        # rotation around y
        tilt   = sign*float(self.tilt)

        # Length of the crystal box. When tilted, two of its corners stick out by
        # width/2*|sin(tilt)| along z, so the box is shortened such that it stays
        # inside its container (of the element length, minus 1 nm on each side).
        # Otherwise the crystal overlaps with the container, and the fast
        # simulation loses track of the crystal envelope (G4Exception FastSim011).
        # This is a negligible change (nm, compared to mm).
        box_length = (length - 2.e-9 - width*abs(np.sin(tilt)))/np.cos(tilt)

        # Center of the crystal box in the bending frame, before tilting
        dist = 0.1 if self.jaw_U is None else sign*float(self.jaw_U)  # open crystal: far away
        x_center = dist + width/2
        # Keep the upstream inner corner at `dist` when rotating around the center:
        # corner relative to center is (dx, dz) = (-width/2, -box_length/2);
        # rotation around y: x' = x cos + z sin
        dx, dz = -width/2, -box_length/2
        dx_rot = dx*np.cos(tilt) + dz*np.sin(tilt)
        x_center += dx - dx_rot
        if tilt != 0:
            # The z-shift of the upstream inner corner, see the TODO above
            dz_corner = -dx*np.sin(tilt) + dz*np.cos(tilt) - dz
            warnings.warn(f"BdsimCrystal {self.name}: the tilt is applied around the center "
                          f"of the crystal in BDSIM, not around its upstream corner as in "
                          f"xcoll. The upstream corner is shifted longitudinally by "
                          f"{dz_corner*1e9:.3g} nm (not compensated yet).",
                          UserWarning, stacklevel=2)

        # Rotation of the bending frame w.r.t. the lab frame
        rotation = np.deg2rad(float(self.angle)) + (0 if sign == 1 else np.pi)
        offset_x = x_center*np.cos(rotation)
        offset_y = x_center*np.sin(rotation)

        # The container must hold the (tilted) crystal and reach the beam axis.
        # Make it wide anyway, as particles leaving the container sideways are
        # not seen by the output sampler (and hence count as lost).
        horizontal_width = max(2*max(abs(x_center) + width, height) + 0.01,
                               _DEFAULT_HORIZONTAL_WIDTH)

        g4el = self._new_bdsim_element('usercomponent')
        # set_value: the element attributes are read-only in the python bindings of BDSIM >= 1.8
        g4el.set_value('userTypeName', 'crystaldeflector')
        g4el.set_value('xsize',             width)
        g4el.set_value('ysize',             height)
        g4el.set_value('materialThickness', box_length)   # avoid touching the container
        g4el.set_value('axisX',             0.)
        # Geant4 applies the placement rotation the other way around (passive):
        # axisY = -tilt gives crystal planes with slope +tilt (verified against
        # EverestCrystal: the same incoming angle is channelled, on both sides)
        g4el.set_value('axisY',             -tilt)
        g4el.set_value('axisZ',             0.)
        g4el.set_value('offsetX',           float(offset_x))
        g4el.set_value('offsetY',           float(offset_y))
        g4el.set_value('tilt',              float(rotation))
        g4el.set_value('horizontalWidth',   float(horizontal_width))
        g4el.set_value('vacuumMaterial',    'vacuum')

        planes = _LATTICE_TO_PLANES.get(self.lattice, self.lattice)
        bending_angle = abs(float(self.bending_angle))   # direction is set by `rotation`
        region = f'crystal_{str(self.geant4_id).strip()}'  # one region per crystal
        g4el.set_value('userParameters', f"crystalRegion:{region} "
                                         + f"crystalBendingAngle:{bending_angle!r} "
                                         + f"crystalLattice:{planes} "
                                         + f"radiationModel:{'true' if self.radiation_model else 'false'}")
        return g4el

    def _bdsim_header(self):
        hdr = super()._bdsim_header()
        hdr.update({
            "angle":         float(self.angle),
            "jaw":           None if self.jaw is None else float(self.jaw),
            "tilt":          float(self.tilt),
            "side":          self.side,
            "width":         float(self.width),
            "height":        float(self.height),
            "bending_angle": float(self.bending_angle),
            "lattice":       self.lattice,
        })
        return hdr
