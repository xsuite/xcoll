# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2024.                 #
# ######################################### #

import numpy as np
from warnings import warn
from numbers import Number
from collections import Counter

import xtrack as xt

from .beam_elements import (element_classes, collimator_classes, block_classes,
                            crystal_classes)
from .optics import _UNSET, _validate_reference_emittance, _normalized_emittance


def _iterable(obj):
    return  hasattr(obj, '__iter__') and not isinstance(obj, str)


class XcollLineAPI:
    def __init__(self, line):
        self._line = line
        self._scattering = XcollScatteringAPI(line=line)
        self._collimators = XcollCollimatorAPI(line=line)
        # Backwards compatibility
        if not hasattr(self.line, '_scattering') or self.line._scattering is None:
            self.line._scattering = self._scattering
        if not hasattr(self.line, '_collimators') or self.line._collimators is None:
            self.line._collimators = self._collimators

    @property
    def line(self):
        return self._line

    @property
    def scattering(self):
        """
        Interface to Xcoll scattering tools for this line.

        Returns
        -------
        scattering : object
            Xcoll scattering API bound to this line.
        """
        return self._scattering

    @property
    def collimators(self):
        """
        Interface to Xcoll collimator tools for this line.

        Returns
        -------
        collimators : object
            Xcoll collimator API bound to this line.
        """
        return self._collimators

    @property
    def beamgas(self):
        """
        Beam-gas scattering simulation of the line.

        Returns
        -------
        beamgas : xcoll.BeamGasGenerator
            Generator bound to the line, to install and configure the
            beam-gas markers, generate the scattered particles and analyse
            them.
        """
        from .beamgas.generator import BeamGasGenerator

        return BeamGasGenerator(self.line)


class XcollLineAccessor:
    _typename = 'element'

    def __init__(self, line, names=None):
        super().__setattr__('_line', line)
        super().__setattr__('_env', line.env)
        if names:
            super().__setattr__('names', names)
            # self.names = names

    @property
    def env(self):
        return self._env

    @property
    def line(self):
        return self._line

    @property
    def _coll_dict(self):
        return {name: self.line.get(name) for name in self.names}

    def keys(self):
        return self._coll_dict.keys()

    def values(self):
        return self._coll_dict.values()

    def items(self):
        return self._coll_dict.items()

    def __iter__(self):
        super().__setattr__('_iter_names', iter(self.names))
        return self

    def __next__(self):
        try:
            name = next(self._iter_names)
        except StopIteration:
            raise StopIteration
        else:
            return self.line[name]

    def __len__(self):
        return len(self.names)

    def __contains__(self, key):
        return key in self.names

    def __getattr__(self, attr):
        properties = {}
        for name, el in self.items():
            if hasattr(el, attr):
                properties[name] = getattr(el, attr)
        if len(properties) == 0:
            raise AttributeError(f"Attribute `{attr}` not found.")
        if len({tuple(ii) if isinstance(ii, list) else ii
                for ii in properties.values()}) == 1:
            # If all values are the same, return a single value
            return next(iter(properties.values()))
        return properties

    def __setattr__(self, attr, value):
        if isinstance(value, dict):
            for name, el in self.items():
                if name in value:
                    if not hasattr(el, attr):
                        raise AttributeError(f"Attribute `{attr}` not found in"
                                             f" {self._typename} `{name}`.")
                    setattr(el, attr, value[name])
        else:
            # If value is not a dict, we assume it is a single value to
            # set for all collimators
            for name, el in self.items():
                if hasattr(el, attr):
                    setattr(el, attr, value)

    def __getitem__(self, name):
        if name in self.names:
            return self.line[name]
        else:
            raise ValueError(f"{self._typename.capitalize()} `{name}` not "
                             f"found in line!")

    def __repr__(self):
        return f"<{self.__class__.__name__} at {hex(id(self))}>"

    def __str__(self):
        if len(self.names) == 0:
            return ''
        res = [f'{self._typename.capitalize()}s:']
        for name in self.names:
            cls_name = self.line[name].__class__.__name__
            res.append(f"    {name:<16} ({cls_name})")
        return "\n".join(res)


class XcollScatteringAPI(XcollLineAccessor):

    @property
    def names(self):
        return _element_names_of_type(self.line, element_classes)

    def enable(self):
        if len(self) == 0:
            print("No xcoll elements found in line.")
        else:
            nemitt_x = None
            nemitt_y = None
            for el in self:
                if hasattr(el, 'optics_ready') and el.optics_ready():
                    if nemitt_x is None:
                        nemitt_x = el.reference_optics.nemitt_x
                    if nemitt_y is None:
                        nemitt_y = el.reference_optics.nemitt_y
                    if not np.isclose(el.reference_optics.nemitt_x, nemitt_x) \
                    or not np.isclose(el.reference_optics.nemitt_y, nemitt_y):
                        raise ValueError("Not all collimators have the same "
                                         "emittance. This is not supported.")
                if hasattr(el, 'enable_scattering'):
                    el.enable_scattering()

    def disable(self):
        if len(self) == 0:
            print("No xcoll elements found in line.")
        else:
            for el in self:
                if hasattr(el, 'disable_scattering'):
                    el.disable_scattering()

    def identify_primary_losses(self):
        if len(self) == 0:
            print("No xcoll elements found in line.")
        else:
            for el in self:
                el.mark_scattered_particles = True


class XcollCollimatorAPI(XcollLineAccessor):
    _typename = 'collimator'

    def __str__(self):
        res = []
        if len(self.families) > 0:
            res.append('Families:')
            for family, names in self.families.items():
                res.append(f"    {family:8}: {', '.join(names)}")
            res.append('')
        res.append(super().__str__())
        return "\n".join(res)

    @property
    def names(self):
        return _element_names_of_type(self.line, collimator_classes)

    @property
    def families(self):
        families = {}
        missing = object()
        has_family = False
        for name in self.names:
            family = getattr(self.line.get(name), 'family', missing)
            if family is missing:
                family = 'no family'
            else:
                has_family = True
            families.setdefault(family, []).append(name)
        return families if has_family else {}

    def __getitem__(self, name):
        # We can getitem by name or family, so we overwrite the super method
        families = self.families
        if name in families:
            return XcollLineAccessor(line=self.line, names=families[name])
        elif name in self.names:
            return self.line[name]
        else:
            raise ValueError(f"Neither family nor collimator `{name}` found in"
                             f" line!")

    def generate_pencil(self, name, num_particles, *, side='+-', pencil_spread=1e-6,
                        impact_parameter=0, sigma_z=7.61e-2, twiss=None, longitudinal=None,
                        longitudinal_betatron_cut=None, tw=None, **kwargs):
        """Generate a pencil beam on the named collimator or crystal."""
        from .initial_distribution import generate_pencil_on_collimator
        return generate_pencil_on_collimator(
            line=self.line, name=name, num_particles=num_particles, side=side,
            pencil_spread=pencil_spread, impact_parameter=impact_parameter,
            sigma_z=sigma_z, twiss=twiss, longitudinal=longitudinal,
            longitudinal_betatron_cut=longitudinal_betatron_cut, tw=tw, **kwargs)

    def generate_delta(self, name, *, plane, position_mm,
                       nemitt_x=None, nemitt_y=None, gemitt_x=None, gemitt_y=None,
                       betatron_cut=0, match_at_front=True, twiss=None):
        """Generate momentum offsets from dispersion at the named collimator."""
        from .initial_distribution import generate_delta_from_dispersion
        return generate_delta_from_dispersion(
            line=self.line, at_element=name, plane=plane, position_mm=position_mm,
            nemitt_x=nemitt_x, nemitt_y=nemitt_y,
            gemitt_x=gemitt_x, gemitt_y=gemitt_y, betatron_cut=betatron_cut,
            match_at_front=match_at_front, twiss=twiss)

    def open(self, names=None):
        if names is None:
            names = self.names
        if len(names) == 0:
            print("No collimators found in line.")
        else:
            for coll in names:
                self.line.get(coll).open_jaws(keep_tilts=False)
                self.line.get(coll).gap = None

    def to_parking(self, names=None):
        if names is None:
            names = self.names
        if len(names) == 0:
            print("No collimators found in line.")
        else:
            raise NotImplementedError("Need to move this to new type manager "
                                      "or so.")

    def install(self, names, elements, *, at=None, apertures=None,
                need_apertures=False, s_tol=1.e-6, at_s=None):
        if at_s is not None:
            warn("Warning: `at_s` is deprecated and will be removed in the "
                 "future. Please use `at` instead.", FutureWarning)
            at = at_s
        if not _iterable(names):
            names = [names]
        if not _iterable(elements):
            elements = [elements]
        if not _iterable(at):
            at = [at for _ in range(len(names))]
        if not _iterable(apertures) or len(apertures) != len(names):
            # A single aperture spec (None, an aperture name, a single
            # aperture object, or an [upstream, downstream] pair) is applied
            # to every element. Only when `apertures` already provides
            # exactly one entry per name is it used as a genuine per-element
            # list (one aperture spec per collimator). Each of those entries
            # can in turn be a single aperture spec or its own
            # [upstream, downstream] pair, e.g. for 3 collimators:
            #     apertures = [ap1, [ap2_up, ap2_down], 'ap3_name']
            apertures = [apertures for _ in range(len(names))]
        if len(elements) != len(names):
            raise ValueError("Length of `elements` does not match length of "
                             "`names`.")
        if len(at) != len(names):
            raise ValueError("Length of `at` does not match length of "
                             "`names`.")
        if len(apertures) != len(names):
            raise ValueError("Length of `apertures` does not match length of "
                             "`names`.")
        length = np.array([coll.length for coll in elements])

        # Verify elements
        for name, el in zip(names, elements):
            if not isinstance(el, block_classes):
                raise ValueError(f"Element {el} is not a valid block or "
                                 f"collimator class.")
            el._tracking = False
            if el.name is None:
                el.name = name

        # Get positions
        tt = self.line.get_table()
        table_names = set(tt.name)
        s_start = []
        for name, s, l in zip(names, at, length):
            if s is not None and not isinstance(s, Number):
                # TODO: this could be generalised to allow the same API as
                # line.insert, however, this has to be implemented cautiously
                # and well-tested.
                raise NotImplementedError("`at` must be a number indicating "
                                    "the s position of the blow-up element.")
            existing_length = 0
            if name in table_names:
                if hasattr(self.line[name], 'length'):
                    existing_length = self.line[name].length
                else:
                    existing_length = 0
                existing_s = tt['s_start', name]
                new_s = existing_s + existing_length/2. - l/2
                if s is not None and not np.isclose(s, new_s, atol=s_tol):
                    raise ValueError(f"Element {name} already exists in line "
                            f"at location {existing_s} with length "
                            f"{existing_length}. Provided `at` = {s} is "
                            f"different from the existing one. Please provide "
                            f"an `at` for this element that corresponds to the"
                            f" existing location or use `at=None`, or remove "
                            f"the element first.")
                s = new_s
            elif s is None:
                raise ValueError(f"Element {name} not found in line. Need to "
                                 f"manually provide `at`.")
            s_start.append(s)
        s_start = np.array(s_start)
        s_end = s_start + length

        # Check positions
        l_line = tt.s_end[-1]
        for s1, s2, name in zip(s_start, s_end, names):
            if s1 <= s_tol:
                raise ValueError(f"Position of {name} too close to start of "
                                 f"line. Please cycle.")
            if s2 >= l_line - s_tol:
                raise ValueError(f"Position of {name} too close to end of "
                                 f"line. Please cycle.")

        # Identify collimators that can replace existing elements inplace
        direct_replacements = set()
        occurrences = Counter(self.line.element_names)
        drift_like_classes = (xt.Drift, xt.DriftExact, xt.Device)
        for name, el, s1 in zip(names, elements, s_start):
            if occurrences[name] != 1:
                continue
            old = self.line.get(name)
            if not isinstance(old, drift_like_classes):
                continue
            idx = tt.rows.get_index(name)
            old_length = tt.s_end[idx] - tt.s_start[idx]
            if not np.isclose(old_length, el.length, atol=s_tol, rtol=0):
                continue
            if not np.isclose(tt.s_start[idx], s1, atol=s_tol, rtol=0):
                continue
            direct_replacements.add(name)

        # Look for apertures
        aper_upstream = []
        aper_downstream = []
        if need_apertures:
            aperture_table = (
                tt.rows.match('Limit.*', 'element_type')
                if any(aper is None for aper in apertures)
                else None
            )
        for s1, s2, name, aper in zip(s_start, s_end, names, apertures):
            if need_apertures:
                aper1, aper2 = self.find_aperture(
                    name, s_start=s1, s_end=s2,
                    aperture=aper, aperture_table=aperture_table,
                    s_tol=s_tol
                )
            else:
                aper1 = aper2 = None
            aper_upstream.append(aper1)
            aper_downstream.append(aper2)

        # Remove elements at location of collimator (by changing them
        # into markers) and add pointers to line and names to elements
        to_remove = []
        for s1, s2, name, el in zip(s_start, s_end, names, elements):
            if name not in direct_replacements:
                self.prepare_space(
                    name, s_start=s1, s_end=s2, table=tt, s_tol=s_tol,
                    to_remove=to_remove
                )
            el._line = self.line
            el._name = name

        # Install
        env = self.line.env
        insertions = []
        to_delete = []
        for nn, ee, ss in zip(names, elements, s_start):
            if nn in direct_replacements:
                # Only the fallback elements require normal insertion
                continue
            if nn in env.elements:
                to_remove.append(nn)
                to_delete.append(nn)
            insertions.append(env.place(nn, at=ss, anchor='start'))

        # We are modifying the line, even if no insert/remove is needed
        self.line._method_incompatible_with_compose()
        self.line.discard_tracker()

        if to_remove:
            # Replaces it with a drift if needed
            self.line.remove(list(dict.fromkeys(to_remove)), s_tol=s_tol)

        # Remove the old placeholders for fallback installations
        for nn in to_delete:
            del env.elements[nn]

        # Register fallback collimators
        for nn, ee in zip(names, elements):
            if nn not in direct_replacements:
                env.elements[nn] = ee

        # Insert only collimators requiring geometric changes
        if insertions:
            self.line.insert(insertions, s_tol=s_tol)

        # Directly replace existing drift-like placeholders
        for nn, ee in zip(names, elements):
            if nn in direct_replacements:
                env._element_dict[nn] = ee

        # Register an aperture, reusing its name where possible.
        element_names = self.line.element_names
        used_names = set(element_names)
        def register_aperture(name, aperture):
            if name in env.elements:
                if env.get(name) is aperture and name not in used_names:
                    # The aperture was removed from the line, but is still
                    # registered in the environment. Reuse it directly.
                    used_names.add(name)
                    return name
                # Genuine name collision: find an unused name.
                base = name
                idx = 1
                while name in env or name in used_names:
                    name = f'{base}_{idx}'
                    idx += 1
            env.elements[name] = aperture
            used_names.add(name)
            return name

        # Add apertures only where not already present
        if need_apertures:
            name_set = set(names)
            name_to_idx = {
                nn: ii for ii, nn in enumerate(element_names)
                if nn in name_set
            }
            aperture_names = {}
            for name, spec, aper1, aper2 in zip(
                names, apertures, aper_upstream, aper_downstream
            ):
                # The fallback insertion may have changed the neighbours
                idx = name_to_idx[name]
                reuse = spec is None
                has_upstream = (
                    reuse
                    and idx > 0
                    and xt.line._is_aperture(
                        self.line.get(element_names[idx - 1]), self.line
                    )
                )
                has_downstream = (
                    reuse
                    and idx < len(element_names) - 1
                    and xt.line._is_aperture(
                        self.line.get(element_names[idx + 1]), self.line
                    )
                )
                nn1 = None
                nn2 = None
                if not has_upstream:
                    nn1 = register_aperture(f'{name}/aper_start', aper1)
                if not has_downstream:
                    nn2 = register_aperture(f'{name}/aper_end', aper2)
                if nn1 is not None or nn2 is not None:
                    aperture_names[name] = (nn1, nn2)
            # Only reconstruct the sequence if new apertures are needed
            if aperture_names:
                new_names = []
                for nn in element_names:
                    if nn in aperture_names:
                        upstream, downstream = aperture_names[nn]
                        if upstream is not None:
                            new_names.append(upstream)
                        new_names.append(nn)
                        if downstream is not None:
                            new_names.append(downstream)
                    else:
                        new_names.append(nn)
                element_names[:] = new_names

    def find_aperture(self, name, *, s_start, s_end, aperture=None,
                      table=None, aperture_table=None, s_tol=1.e-6):
        if aperture is not None:
            if isinstance(aperture, str):
                try:
                    aper1 = self.env.get(aperture)
                except KeyError:
                    aper1 = self.line.get(aperture)
                aper2 = aper1
            elif _iterable(aperture):
                if len(aperture) == 1:
                    aperture = [aperture[0], aperture[0]]
                elif len(aperture) != 2:
                    raise ValueError("The value `aperture` should be None or "
                                     "a list [upstream, downstream].")
                if aperture[0] is None or aperture[1] is None:
                    raise ValueError("Both upstream and downstream apertures "
                                     "must be provided if `aperture` is a "
                                     "list.")
                if isinstance(aperture[0], str):
                    try:
                        aper1 = self.env.get(aperture[0])
                    except KeyError:
                        aper1 = self.line.get(aperture[0])
                else:
                    aper1 = aperture[0]
                if isinstance(aperture[1], str):
                    try:
                        aper2 = self.env.get(aperture[1])
                    except KeyError:
                        aper2 = self.line.get(aperture[1])
                else:
                    aper2 = aperture[1]
            else:
                aper1 = aperture
                aper2 = aperture
            if not xt.line._is_aperture(aper1, self.line):
                raise ValueError(f"Not a valid aperture: {aper1}")
            if not xt.line._is_aperture(aper2, self.line):
                raise ValueError(f"Not a valid aperture: {aper2}")
            return aper1, aper2

        else:
            if aperture_table is None:
                if table is None:
                    table = self.line.get_table()
                aperture_table = table.rows.match('Limit.*', 'element_type')
            s = aperture_table.s
            s_centre = (s_start + s_end) / 2
            # Upstream aperture: last aperture between start and centre
            i0 = np.searchsorted(s, s_start - s_tol, side='left')
            i1 = np.searchsorted(s, s_centre + s_tol, side='right')
            aper1 = None
            if i0 < i1:
                idx = i1 - 1
                aper_name = aperture_table.name[idx]
                aper1 = self.line.get(aper_name)
                if aper1.transformations_active:
                    s_aper = aperture_table.s_start[idx]
                    if not np.isclose(s_aper, s_start, atol=s_tol):
                        print(f"Warning: Using aperture {aper_name} upstream "
                            f"of {name}, but transformations are present. "
                            f"Proceed with caution.")
            # Downstream aperture: first aperture between centre and end
            i0 = np.searchsorted(s, s_centre - s_tol, side='left')
            i1 = np.searchsorted(s, s_end + s_tol, side='right')
            aper2 = None
            if i0 < i1:
                idx = i0
                aper_name = aperture_table.name[idx]
                aper2 = self.line.get(aper_name)
                if aper2.transformations_active:
                    s_aper = aperture_table.s_end[idx]
                    if not np.isclose(s_aper, s_end, atol=s_tol):
                        print(f"Warning: Using aperture {aper_name} downstream "
                            f"of {name}, but transformations are present. "
                            f"Proceed with caution.")
            # Fallback if only one aperture was found
            if aper1 is None and aper2 is not None:
                aper1 = aper2
            elif aper2 is None and aper1 is not None:
                aper2 = aper1
            elif aper1 is None and aper2 is None:
                raise ValueError(f"No aperture found for {name}! "
                                f"Please provide one.")
            return aper1, aper2

    def prepare_space(self, name, *, s_start, s_end, table=None,
                      s_tol=1.e-6, to_remove=None):
        if table is None:
            table = self.line.get_table()
        if to_remove is None:
            to_remove = []
        # Find the relevant rows without constructing a new table
        s = table.s
        i0 = np.searchsorted(s, s_start - s_tol, side='left')
        i1 = np.searchsorted(s, s_end + s_tol, side='right')
        # Preserve the original exclusion of the final selected row
        i1 = max(i0, i1 - 1)
        for el_name, el_type in zip(table.name[i0:i1], table.element_type[i0:i1]):
            if (el_type in ('Marker', 'Device', 'ThickSliceDevice')
                or el_type.startswith('Drift')):
                continue
            if not el_type.startswith('Limit'):
                print(f"Warning: Removed active element {el_name} "
                    f"at location inside collimator {name}!")
            to_remove.append(el_name)
        return to_remove

    def get_optics_at(self, names=None, *, positions=None, twiss=None):
        """Get optics at the requested positions for one or more collimators.

        Positions are 'upstream', 'centre', 'downstream', or distances in
        metres from the entrance (inside every selected collimator).
        Returns a combined Table with absolute s and local s_rel, indexed by
        collimator name. Interior rows contain nominal linear drift optics.
        If positions is omitted, return the historical boundary-table pair.
        """
        from .optics import _get_optics_at_positions
        if names is None:
            names = self.names
        elif not _iterable(names):
            names = [names]
        names = list(names)
        if twiss is None:
            twiss = self.line.twiss()
        if positions is None:
            coll_entry_indices = twiss.rows.indices[names]
            tw_entry = twiss.rows[coll_entry_indices]
            tw_exit = twiss.rows[coll_entry_indices+1]
            tw_exit.name = tw_entry.name
            return tw_entry, tw_exit
        elements = [self.line.get(name) for name in names]
        if any(not isinstance(el, collimator_classes) for el in elements):
            raise ValueError("Need to provide valid collimator names.")
        if any(not el.behaves_like_drift for el in elements):
            raise NotImplementedError("Interior optics require drift-like collimators.")
        lengths = [el.length for el in elements]
        return _get_optics_at_positions(twiss, names, lengths, positions)

    @property
    def reference_optics(self):
        """Combined snapshot of all currently assigned reference optics."""
        from .optics import _combine_reference_optics
        tables = [(name, coll.reference_optics) for name, coll in self.items()
                  if coll.reference_optics is not None]
        return _combine_reference_optics(tables)

    def set_reference_emittance(self, *, nemitt_x=_UNSET, nemitt_y=_UNSET,
                               gemitt_x=_UNSET, gemitt_y=_UNSET, names=None):
        """Set reference emittances without calculating Twiss.

        Geometric ``gemitt_x``/``gemitt_y`` can be supplied instead of the
        corresponding normalized input when the reference optics include
        ``beta_gamma_rel``. Explicit None clears either form.
        Omitted planes remain unchanged; an explicit None clears a plane.
        """
        if gemitt_x is not _UNSET and nemitt_x is not _UNSET:
            raise ValueError('Cannot provide both nemitt_x and gemitt_x.')
        if gemitt_y is not _UNSET and nemitt_y is not _UNSET:
            raise ValueError('Cannot provide both nemitt_y and gemitt_y.')
        # Clearing a plane needs no reference-energy metadata.
        if gemitt_x is None:
            nemitt_x, gemitt_x = None, _UNSET
        if gemitt_y is None:
            nemitt_y, gemitt_y = None, _UNSET
        if (nemitt_x is _UNSET and nemitt_y is _UNSET
                and gemitt_x is _UNSET and gemitt_y is _UNSET):
            return
        if names is None:
            names = self.names
        elif not _iterable(names):
            names = [names]
        collimators = [self.line.get(name) for name in names]
        if any(not isinstance(coll, collimator_classes) for coll in collimators):
            raise ValueError("Need to provide valid collimator names.")
        # Validate both planes before modifying any collimator.
        if nemitt_x is not _UNSET:
            nemitt_x = _validate_reference_emittance(nemitt_x, 'x')
        if nemitt_y is not _UNSET:
            nemitt_y = _validate_reference_emittance(nemitt_y, 'y')
        if gemitt_x is _UNSET and gemitt_y is _UNSET:
            for coll in collimators:
                coll.set_reference_emittance(nemitt_x=nemitt_x, nemitt_y=nemitt_y)
            return
        # Preflight all conversions before modifying any collimator.
        emittances = []
        for coll in collimators:
            bg = coll.reference_optics.beta_gamma_rel
            ex = (nemitt_x if gemitt_x is _UNSET else
                  _normalized_emittance(None, gemitt_x, bg, 'x'))
            ey = (nemitt_y if gemitt_y is _UNSET else
                  _normalized_emittance(None, gemitt_y, bg, 'y'))
            emittances.append((ex, ey))
        for coll, (ex, ey) in zip(collimators, emittances):
            coll.set_reference_emittance(nemitt_x=ex, nemitt_y=ey)

    def assign_optics(self, *, nemitt_x=None, nemitt_y=None, gemitt_x=None, gemitt_y=None,
                      twiss=None, names=None, positions=None, reference_optics=None):
        """Assign optics to all collimators, or to the specified name(s).

        By default store the upstream, centre and downstream optics.
        Additional positions can be specified as local distances in metres.
        Upstream and downstream positions are required for jaw settings.
        Alternatively, supply an already prepared reference_optics table;
        its metadata is used unless explicit emittances are provided.
        Geometric ``gemitt_x``/``gemitt_y`` are accepted in place of the
        corresponding normalized emittances, using the optics reference energy.
        Only normalised values are stored. Reassigning optics at a new energy
        without explicit emittances uses the new table's emittances or retains
        the previously stored normalised ones.
        """
        if reference_optics is not None and (twiss is not None or positions is not None):
            raise ValueError("Provide either reference_optics or twiss/positions.")
        if names is None:
            names = (self.names if reference_optics is None
                     else list(dict.fromkeys(reference_optics.name)))
        elif not _iterable(names):
            names = [names]
        names = list(names)
        collimators = {name: self.line.get(name) for name in names}
        if any(not isinstance(coll, collimator_classes) for coll in collimators.values()):
            raise ValueError("Need to provide valid collimator names.")
        if not names:
            return
        if reference_optics is None:
            if positions is None:
                positions = ('upstream', 'centre', 'downstream')
            optics = self.get_optics_at(names, positions=positions, twiss=twiss)
        else:
            optics = reference_optics
        if not {'upstream', 'downstream'} <= set(optics.position):
            raise ValueError("Optics assignment requires upstream and downstream positions.")
        beta_gamma_rel = None
        if 'beta_gamma_rel' not in optics.keys():
            beta_gamma_rel = self.line.particle_ref._xobject.gamma0[0]*self.line.particle_ref._xobject.beta0[0]
        for name, coll in collimators.items():
            coll.assign_optics(name=name, nemitt_x=nemitt_x, nemitt_y=nemitt_y,
                               gemitt_x=gemitt_x, gemitt_y=gemitt_y,
                               reference_optics=optics, beta_gamma_rel=beta_gamma_rel)

    def align_to_beam_divergence(self, *, names=None):
        """Align all crystals, or the specified crystal name(s), to beam divergence."""
        if names is None:
            tt = self.line.get_table()
            names = []
            for cc in crystal_classes:
                ttcc = tt.rows.match(element_type=cc.__name__)
                names += list(ttcc.name)
        elif not _iterable(names):
            names = [names]
        crystals = [self.line.get(nn) for nn in names]
        if any(not isinstance(el, crystal_classes) for el in crystals):
            raise ValueError("Need to provide valid crystal names.")
        if len(crystals) == 0:
            warn("No crystals found in line to align to beam divergence.")
        for el in crystals:
            el.align_to_beam_divergence()


def _element_names_of_type(line, classes):
    # Quick accessor to not pass via line.get_table() which is slow
    # Preserve the existing grouping by element class
    groups = {cls.__name__: [] for cls in classes}
    elements = line.element_dict

    for name in line.element_names:
        el = elements[name]
        if isinstance(el, xt.Replica):
            el = el.resolve(line)

        group = groups.get(type(el).__name__)
        if group is not None:
            group.append(name)

    return [name for group in groups.values() for name in group]
