# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2025.                 #
# ######################################### #

import json
import time
from math import degrees, radians
from warnings import warn
from functools import wraps

import xobjects as xo

from .environment import format_fluka_float
from ...beam_elements.base import BaseCollimator
from ...materials import Material
from ...xaux.fileio import _atomic_copy, _atomic_json_dump
from ...xaux import FsPath


def _fedb_write(method):
    @wraps(method)
    def wrapped(self, *args, **kwargs):
        if self._is_null or self.is_generic():
            return method(self, *args, **kwargs)
        import xcoll as xc
        with xc.fluka.interface._locked_fedb(write=True):
            return method(self, *args, **kwargs)
    return wrapped


class FlukaPrototype:
    # This is a registry to keep track of prototypes. If one is already defined,
    # we do not create a new instance but return the existing one
    _registry = []

    def __new__(cls, fedb_series=None, fedb_tag=None, **kwargs):
        _is_null = False
        # If the prototype is already defined, return the existing instance
        if fedb_series is None and fedb_tag is None:
            _is_null = True
        elif fedb_series is None or fedb_tag is None:
            raise ValueError("Both 'fedb_series' and 'fedb_tag' must be provided.")
        else:
            for prototype in FlukaPrototype._registry:
                if prototype.fedb_series.upper() == fedb_series.upper() \
                and prototype.fedb_tag.upper() == fedb_tag.upper() \
                and prototype.__class__ == cls:
                    return prototype
        # Register the new prototype
        self = object.__new__(cls)
        self._is_null = _is_null
        if not _is_null:
            FlukaPrototype._registry.append(self)
        return self

    def __init__(self, fedb_series=None, fedb_tag=None, container=None, *,
                 angle_rad=None, angle_deg=None, angle=None,
                 side=None, width=None, height=None, length=None,
                 tip_thickness=None, tip_material=None,
                 material=None, info=None, extra_commands=None,
                 is_crystal=False, bending_radius=None,
                 allow_prefiltering=None, _allow_generic=False,
                 is_broken=False, _force_init=False, **kwargs):
        if getattr(self, "_initialized", False) and not _force_init:
            return
        if sum(val is not None for val in (angle_rad, angle_deg, angle)) > 1:
            raise ValueError("Use only one of `angle_rad` or `angle_deg`.")
        if angle is not None:
            warn("`angle` is deprecated and will be removed in a future release. "
                 "For FLUKA prototypes and assemblies it still uses radians. "
                 "Use `angle_rad` or `angle_deg` instead.", FutureWarning, stacklevel=2)
            angle_rad = angle
        elif angle_deg is not None:
            angle_rad = radians(angle_deg)
        elif angle_rad is None:
            angle_rad = 0
        self._idx = None
        self._type = self.__class__.__name__[5:].lower()
        self._file_is_valid = None
        # while True:
        #     self._hash = ranID(length=256)
        #     if self._hash not in [pp._hash for pp in FlukaPrototype._registry if pp is not self]:
        #         break
        if self._is_null:
            self._fedb_series = None
            self._fedb_tag = None
            self._container = None
            self._name = None
            self._side = None
            self._angle = None
            self._length = None
            self._width = None
            self._height = None
            self._material = None
            self._is_crystal = None
            self._bending_radius = None
            self._tip_thickness = None
            self._tip_material = None
            self._info = None
            self._extra_commands = None
            self._is_broken = None
            self._initialized = True
            self._allow_prefiltering = False
            return
        if fedb_series == 'generic' and not _allow_generic:
            this_type = self.__class__.__name__[5:].lower()
            raise ValueError(f"Cannot use 'generic' as fedb_series, unless "
                             f"creating a generic {this_type}. Please use "
                             f"xcoll.fluka.create_generic_{this_type}() "
                             f"instead.")
        if allow_prefiltering is None and not is_crystal:
            allow_prefiltering = fedb_series == 'generic'
        self._allow_prefiltering = allow_prefiltering
        self._fedb_series = fedb_series
        self._fedb_tag = fedb_tag
        self._name = fedb_tag
        self._container = container
        if side is not None:
            BaseCollimator.side.fset(self, side)  # This will overwrite the side in the FlukaCollimator
        else:
            self._side = None
        self._angle = angle_rad    # This will adapt the transformation used in the LineBuilder
        self._length = length      # This will adapt the Drift used in pre-tracking (length_front, length_back)
        self._width = width
        self._height = height
        if isinstance(material, dict):
            if material.get('fluka_name') is not None \
            and material['fluka_name'].startswith('XCOLL'):
                # Remove fluka_name for previously auto-generated material,
                # such that the material code can be re-generated
                material.pop('fluka_name')
            material = Material.from_dict(material)
        self._material = material
        self._is_crystal = is_crystal
        self._bending_radius = bending_radius
        self._tip_thickness = tip_thickness
        self._tip_material = tip_material
        self._info = info
        self._extra_commands = extra_commands
        self._is_broken = is_broken
        self._generic_file = None
        self._initialized = True

    def __repr__(self):
        if self._is_null:
            return ''
        info = f" ({self.info})" if self.info else ''
        cry = "crystal " if self.is_crystal else ''
        defunct = " <defunct>" if self.is_defunct() else ''
        return f"{self.__class__.__name__} {cry}'{self.name}': " \
             + f"tag {self.fedb_tag} in {self.fedb_series} series{info}{defunct}"

    def __str__(self):
        if self._is_null:
            return ''
        return self.__repr__()

    # def __eq__(self, other):
    #     if not isinstance(other, FlukaPrototype):
    #         return False
    #     if self._is_null and other._is_null:
    #         return True
    #     if self._is_null != other._is_null:
    #         return False
    #     return deep_equal(self.to_dict(), other.to_dict())

    # def __hash__(self):
    #     return self._hash

    def is_defunct(self):
        if self._is_null:
            return False
        # Needed for proper handling of prototypes that are deleted
        return self not in self._registry

    def is_generic(self):
        if self._is_null:
            return False
        return self.fedb_series.lower() == 'generic'

    @_fedb_write
    def delete(self, **kwargs):
        import xcoll as xc
        if self._is_null:
            return
        while self in self._registry:
            self._registry.remove(self)
        # Remove the file associated with the prototype
        if self.file.exists() or self.file.is_symlink():
            try:
                self.file.unlink()
            except FileNotFoundError:
                pass
        if self.is_generic():
            return
        fedb = xc.fluka.interface.fedb
        meta = fedb / "metadata" / f'{self.fedb_series}_{self.fedb_tag}.inp.json'
        if meta.exists() or meta.is_symlink():
            try:
                meta.unlink()
            except FileNotFoundError:
                pass

    def to_dict(self):
        if self._is_null:
            return {'__class__': self.__class__.__name__}
        if self.is_defunct():
            raise ValueError(f"Cannot serialize defunct {self._type} '{self.name}'!")
        data = {
            '__class__': self.__class__.__name__,
            'name': self.name,
            'fedb_series': self.fedb_series,
            'fedb_tag': self.fedb_tag
        }
        if self.container is not None:
            data['container'] = self.container
        if self.side is not None:
            data['side'] = self.side
        data['angle_deg'] = self.angle_deg
        if self.length is not None:
            data['length'] = self.length
        if self.width is not None:
            data['width'] = self.width
        if self.height is not None:
            data['height'] = self.height
        if self.material is not None:
            data['material'] = self.material.to_dict() if hasattr(self.material, 'to_dict') else self.material
        data['is_crystal'] = self.is_crystal
        if self.bending_radius is not None:
            data['bending_radius'] = self.bending_radius
        if self.info is not None:
            data['info'] = self.info
        data['allow_prefiltering'] = self.allow_prefiltering
        if self.extra_commands is not None:
            data['extra_commands'] = self.extra_commands
        data['is_broken'] = self.is_broken
        return data

    @classmethod
    def from_dict(cls, data):
        # Unlike legacy collimator dictionaries, old FEDB metadata is not
        # supported. Reimport the FEDB to obtain the explicit-unit metadata.
        if 'angle' in data:
            raise ValueError("Obsolete FLUKA prototype/assembly metadata: "
                             "reimport the FEDB using the current Xcoll version.")
        data = data.copy()
        cls = data.pop('__class__', None)
        if cls == 'FlukaPrototype':
            return FlukaPrototype(_allow_generic=True, _force_init=True, **data)
        elif cls == 'FlukaAssembly':
            return FlukaAssembly(_allow_generic=True, _force_init=True, **data)
        else:
            raise ValueError(f"Invalid data format for {cls}.")

    @classmethod
    def from_json(cls, path):
        if isinstance(path, str):
            path = FsPath(path)
        if not path.exists():
            raise FileNotFoundError(f"File {path} does not exist!")
        with path.open('r') as fid:
            data = json.load(fid)
        return cls.from_dict(data)

    @property
    def name(self):
        if self._is_null:
            return None
        return self._name

    @name.setter
    def name(self, val):
        if self._is_null:
            return
        if self.is_defunct():
            raise ValueError(f"Cannot rename defunct {self._type} '{self.name}'!")
        if len(val) > 8:
            raise ValueError(f"Prototype name '{val}' is too long (max. 8 characters).")
        self._name = val

    @property
    def fedb_series(self):
        if self._is_null:
            return None
        return self._fedb_series

    @property
    def fedb_tag(self):
        if self._is_null:
            return None
        return self._fedb_tag

    @property
    def container(self):
        if self._is_null:
            return None
        return self._container

    @property
    def file(self):
        import xcoll as xc
        if self._is_null:
            return None
        if self.is_generic():
            return self._generic_file
        interface = xc.fluka.interface
        interface._assert_fedb_metadata_current()
        fedb = interface.fedb
        file = fedb / "prototypes" / f"{self.fedb_series}_{self.fedb_tag}.inp"
        return file.resolve()

    @file.setter
    def file(self, path):
        import xcoll as xc
        if self._is_null:
            raise ValueError("Cannot set file for a null prototype!")
        if self.is_defunct():
            raise ValueError(f"Cannot set file for defunct {self._type} '{self.name}'!")
        if self.is_generic():
            raise ValueError(f"Cannot set file for generic {self._type} '{self.name}'! "
                            + "These are generated automatically.")
        path = FsPath(path)
        if not path.exists():
            raise FileNotFoundError(f"File {path} does not exist!")
        interface = xc.fluka.interface
        with interface._locked_fedb(write=True):
            fedb = interface.fedb
            target = fedb / "prototypes" / f"{self.fedb_series}_{self.fedb_tag}.inp"
            if path.resolve() != target.resolve():
                _atomic_copy(path, target)
            meta = fedb / "metadata" / f'{self.fedb_series}_{self.fedb_tag}.inp.json'
            _atomic_json_dump(self.to_dict(), meta, indent=4, cls=xo.JEncoder)

    def populate_into_temp_fedb(self, fedb):
        fedb = FsPath(fedb).resolve()
        if not fedb.exists():
            fedb.mkdir(parents=True)
            (fedb / 'assemblies').mkdir(parents=True)
            (fedb / 'stepsizes').mkdir(parents=True)
            (fedb / 'prototypes').mkdir(parents=True)
        if self.is_generic():
            if self.file is None or not self.file.exists():
                raise ValueError(f"Missing file for generic prototype '{self.name}'!")
            return  # Generic prototypes are generated automatically
        prot_link = fedb / 'prototypes' / f'{self.file.stem}.inp'
        if not prot_link.exists() and self.file is not None:
            prot_link.symlink_to(self.file)

    def exists(self):
        if self.is_generic():
            return True
        if self._is_null or self.file is None or not self.file.exists() \
        or self.is_defunct():
            return False
        return True

    def assert_exists(self):
        if not self.exists():
            raise ValueError(f"{self._type.capitalize()} '{self.name}' "
                            + f"does not exist in the FEDB!")

    @property
    def side(self):
        if self._is_null:
            return None
        return BaseCollimator.side.fget(self)

    @property
    def angle_rad(self):
        if self._is_null:
            return None
        return self._angle

    @property
    def angle_deg(self):
        angle_rad = self.angle_rad
        return None if angle_rad is None else degrees(angle_rad)

    @property
    def angle(self):
        warn("`angle` is deprecated and will be removed in a future release. "
             "For FLUKA prototypes and assemblies it still uses radians. "
             "Use `angle_rad` or `angle_deg` instead.", FutureWarning, stacklevel=2)
        return self.angle_rad

    @property
    def length(self):
        if self._is_null:
            return None
        return self._length

    @property
    def width(self):
        if self._is_null:
            return None
        return self._width

    @property
    def height(self):
        if self._is_null:
            return None
        return self._height

    @property
    def material(self):
        if self._is_null:
            return None
        return self._material

    @property
    def is_crystal(self):
        if self._is_null:
            return None
        return self._is_crystal

    @property
    def bending_radius(self):
        if self._is_null or not self.is_crystal:
            return None
        return self._bending_radius

    @property
    def tip_thickness(self):
        if self._is_null:
            return None
        return self._tip_thickness

    @property
    def tip_material(self):
        if self._is_null:
            return None
        return self._tip_material

    @property
    def info(self):
        if self._is_null:
            return None
        return self._info

    @property
    def allow_prefiltering(self):
        if self._is_null:
            return None
        return self._allow_prefiltering

    @property
    def extra_commands(self):
        if self._is_null:
            return None
        return self._extra_commands

    @property
    def is_broken(self):
        if self._is_null:
            return None
        return self._is_broken

    @property
    def fluka_position(self):
        if self._idx is None:
            return None
        # Maximum positions for the parking region:
        # x in [-3000.0, 3000.0], y in [-4000.0, -2000.0], z in [0.0, 1.E5]
        return 0., 0., 0., (self._idx%5-2)*500.0 , -3000., (self._idx//5+1)*1000.0

    def generate_code(self, idx=0, elements=[]):
        import xcoll as xc
        if self._is_null:
            raise ValueError(f"Cannot generate code for null {self._type}!")
        if self.is_defunct():
            raise ValueError(f"Cannot generate code for defunct {self._type} '{self.name}'!")
        if not self.exists():
            raise ValueError(f"{self._type.capitalize()} '{self.name}' "
                           + f"does not exist in the FEDB!")
        self.check_file_valid()
        _type = 'ASSEMBLY' if isinstance(self, FlukaAssembly) else 'PROTOTYPE'
        prot  = f"{_type:9}     {self.name}\n"
        prot += f"FEDB_SERIES   {self.fedb_series}\n"
        prot += f"FEDB_TAG      {self.fedb_tag}\n"
        if isinstance(self, FlukaPrototype) and self.container is not None:
            prot += f"CONTAINER     {self.container}\n"
        prot += f"ROT-DEFI  "
        self._idx = idx  # Store the index for fluka_position property
        for value in self.fluka_position:
            prot += format_fluka_float(value)
        prot += " proto\n"
        if self._extra_commands:
            if hasattr(self._extra_commands, "__iter__") \
            and not isinstance(self._extra_commands, str):
                prot += "\n".join(self._extra_commands) + "\n"
            else:
                prot += self._extra_commands + "\n"
        maps = []
        for element in elements:
            if not hasattr(element, 'name'):
                raise ValueError(f"Element {element} has no `name` variable! "
                               + f"Cannot assign to a {self._type}!")
            if not isinstance(element, xc.fluka.engine._element_classes):
                raise ValueError(f"Element {element.name} is not a FLUKA element! "
                               + f"Cannot assign to a {self._type}!")
            if not element.assembly is self:
                raise ValueError(f"Element '{element.name}' is not assigned to "
                               + f"{self._type} '{self.name}'!")
            maps.append(f" {element.name.upper()}")
        if len(maps) > 0:
            prot_map = [f"MAP_ENTRIES  "]
            for element in maps:
                if len(prot_map[-1] + element) > 75:
                    prot_map.append(f"MAP_ENTRIES  ")
                prot_map[-1] += element
            prot += "\n".join(prot_map) + "\n"
        prot += '#'
        return prot

    def _check_name_clash(self, existing_names):
        if self.name.upper() in existing_names:
            i = 0
            while True:
                new_name = f"{self.name}{i}"
                if new_name.upper() not in existing_names:
                    print(f"Warning: {self._type.capitalize()} name {self.name} "
                        + f"already in use. Renaming to '{new_name}'.")
                    self.name = new_name
                    break
                i += 1
        existing_names.append(self.name.upper())

    @classmethod
    def _group_elements_by_prototype(cls, elements):
        import xcoll as xc
        # Sort elements by their assigned prototype/assembly
        all_prototypes = {}
        all_assemblies = {}
        if not hasattr(elements, '__iter__'):
            elements = [elements]
        for element in elements:
            if not isinstance(element, xc.fluka.engine._element_classes):
                raise ValueError(f"Element {element.name} is not a FLUKA element! "
                               + f"Cannot generate prototypes file!")
            assm = element.assembly
            if assm is None:
                raise ValueError(f"Element '{element.name}' has no assigned prototype! "
                               + f"Cannot generate prototypes file!")
            if isinstance(assm, FlukaAssembly):
                if assm not in all_assemblies:
                    all_assemblies[assm] = []
                all_assemblies[assm].append(element)
            elif isinstance(assm, FlukaPrototype):
                if assm not in all_prototypes:
                    all_prototypes[assm] = []
                all_prototypes[assm].append(element)
            else:
                raise ValueError(f"Element '{element.name}' has an invalid assigned prototype! "
                               + f"Cannot generate prototypes file!")
        return all_prototypes, all_assemblies

    @classmethod
    def make_prototypes_file(cls, elements, save=True, path=None):
        all_prototypes, all_assemblies = cls._group_elements_by_prototype(elements)
        # Generate code
        file_content = ["#...+....1....+....2....+....3....+....4....+....5....+....6....+....7....+....8"]
        i = 0  # Initialise i in case there are no prototypes
        existing_names = []
        # First the prototypes
        for i, (pro, els) in enumerate(all_prototypes.items()):
            assert isinstance(pro, FlukaPrototype)
            pro._check_name_clash(existing_names)
            file_content.append(pro.generate_code(idx=i, elements=els))
        # Then the assemblies
        for j, (assm, els) in enumerate(all_assemblies.items()):
            assert isinstance(assm, FlukaAssembly)
            assm._check_name_clash(existing_names)
            file_content.append(assm.generate_code(idx=i+j+1, elements=els))
        # Sanity check
        all_names = [assm.name for assm in (all_prototypes | all_assemblies).keys()]
        if len(all_names) != len(set(all_names)):
            raise ValueError("Duplicate prototype/assembly names found! "
                           + "Cannot generate prototypes file!")
        # Finalise
        file_content = "\n".join(file_content)
        if save:
            if path is None:
                path = FsPath.cwd()
            with (path / "prototypes.lbp").open("w") as fp:
                fp.write(file_content)
        return file_content

    @classmethod
    def inspect_prototypes_file(cls, elements, prototypes_file=None):
        if prototypes_file is None:
            prototypes_file = FsPath.cwd() / "prototypes.lbp"
        prototypes_in_file = {}
        with FsPath(prototypes_file).open("r") as fp:
            name = None
            for line in fp.readlines():
                line = line.strip()
                if line.startswith("#") or len(line) == 0:
                    continue
                if line.startswith("PROTOTYPE"):
                    name = line.split()[1]
                    prototypes_in_file[name] = {'type': 'PROTOTYPE'}
                elif line.startswith("ASSEMBLY"):
                    name = line.split()[1]
                    prototypes_in_file[name] = {'type': 'ASSEMBLY'}
                elif line.startswith("FEDB_SERIES"):
                    if name is None:
                        raise ValueError(f"File {prototypes_file} malformed ("
                                    + "FEDB_SERIES without PROTOTYPE or ASSEMBLY)!")
                    prototypes_in_file[name]['fedb_series'] = line.split()[1]
                elif line.startswith("FEDB_TAG"):
                    if name is None:
                        raise ValueError(f"File {prototypes_file} malformed ("
                                    + "FEDB_TAG without PROTOTYPE or ASSEMBLY)!")
                    prototypes_in_file[name]['fedb_tag'] = line.split()[1]
                elif line.startswith("MAP_ENTRIES"):
                    if name is None:
                        raise ValueError(f"File {prototypes_file} malformed ("
                                    + "MAP_ENTRIES without PROTOTYPE or ASSEMBLY)!")
                    if 'elements' not in prototypes_in_file[name]:
                        prototypes_in_file[name]['elements'] = []
                    prototypes_in_file[name]['elements'] += line.split()[1:]
        prototypes, assemblies = cls._group_elements_by_prototype(elements)
        for prototype, els in (prototypes | assemblies).items():
            if prototype.name not in prototypes_in_file:
                raise ValueError(f"Prototype {prototype.name} (in {prototype.fedb_series}) not found in prototypes file!")
            else:
                _type = 'ASSEMBLY' if isinstance(prototype, FlukaAssembly) else 'PROTOTYPE'
                if _type != prototypes_in_file[prototype.name]['type']:
                    raise ValueError(f"Wrong type for {prototype.name} (in {prototype.fedb_series}) (expected "
                                  + f"{prototype._type.upper()}, got "
                                  + f"{prototypes_in_file[prototype.name]['type']})!")
                if 'fedb_series' not in prototypes_in_file[prototype.name]:
                    raise ValueError(f"FEDB_SERIES for {prototype.name} (in {prototype.fedb_series}) not found in prototypes file!")
                if prototype.fedb_series != prototypes_in_file[prototype.name]['fedb_series']:
                    raise ValueError(f"Wrong fedb_series for {prototype.name} (in {prototype.fedb_series}) (expected "
                                   + f"{prototype.fedb_series}, got "
                                   + f"{prototypes_in_file[prototype.name]['fedb_series']})!")
                if 'fedb_tag' not in prototypes_in_file[prototype.name]:
                    raise ValueError(f"FEDB_TAG for {prototype.name} (in {prototype.fedb_series}) not found in prototypes file!")
                if prototype.fedb_tag != prototypes_in_file[prototype.name]['fedb_tag']:
                    raise ValueError(f"Wrong fedb_tag for {prototype.name} (in {prototype.fedb_series}) (expected "
                                   + f"{prototype.fedb_tag}, got "
                                   + f"{prototypes_in_file[prototype.name]['fedb_tag']})!")
                if 'elements' not in prototypes_in_file[prototype.name]:
                    raise ValueError(f"MAP_ENTRIES for {prototype.name} (in {prototype.fedb_series}) not found in prototypes file!")
                for element in els:
                    if element.name.upper() not in prototypes_in_file[prototype.name]['elements']:
                        raise ValueError(f"Element {element.name} not found in prototypes file!")

    @property
    def dependant_assemblies(self):
        """Return a list of all assemblies that depend on this prototype."""
        if self._is_null:
            return []
        assemblies = []
        for assembly in FlukaPrototype._registry:
            if isinstance(assembly, FlukaAssembly) \
            and assembly.fedb_series == self.fedb_series:
                if self in assembly.prototypes:
                    assemblies.append(assembly)
        return assemblies

    def check_file_valid(self, raise_error=True):
        return True

    def view(self, show=True, keep_files=False):
        import xcoll as xc
        if self.exists():
            xc.fluka.interface.test_assembly(self.fedb_series, self.fedb_tag, show=show,
                                               keep_files=keep_files)


class FlukaAssembly(FlukaPrototype):

    @_fedb_write
    def delete(self, _ignore_files=False, **kwargs):
        import xcoll as xc
        if self._is_null:
            return
        # Remove prototypes if no other assembly depends on them
        if self.file.exists() or not _ignore_files:
            try:
                to_delete = []  # Need to do like this to avoid prototypes spawning again (during checking of dependant assemblies)
                for pro in self.prototypes:
                    if pro.dependant_assemblies == [self]:
                        to_delete.append(pro)
                for pro in to_delete:
                    # Only delete the prototype if no other assembly depends on it
                    try:
                        pro.delete()
                    except Exception as e:
                        print(f"Could not remove prototype '{pro.name}': {e}")
            except Exception as e:
                print(f"Could not remove all dependent prototypes.\n{e}")
        # Remove the assembly from the registry of all prototypes
        while self in FlukaPrototype._registry:
            FlukaPrototype._registry.remove(self)
        # Remove the file associated with the assembly
        if self.file.exists() or self.file.is_symlink():
            try:
                self.file.unlink()
            except FileNotFoundError:
                pass
        if self.is_generic():
            return
        fedb = xc.fluka.interface.fedb
        meta = fedb / "metadata" / f'{self.fedb_series}_{self.fedb_tag}.lbp.json'
        if meta.exists() or meta.is_symlink():
            meta.unlink()

    @property
    def file(self):
        import xcoll as xc
        if self._is_null:
            return None
        if self.is_generic():
            return self._generic_file
        interface = xc.fluka.interface
        interface._assert_fedb_metadata_current()
        fedb = interface.fedb
        file = fedb / "assemblies" / f"{self.fedb_series}_{self.fedb_tag}.lbp"
        return file.resolve()

    @file.setter
    def file(self, path):
        import xcoll as xc
        if self._is_null:
            raise ValueError("Cannot set file for a null assembly!")
        if self.is_defunct():
            raise ValueError(f"Cannot set file for defunct assembly '{self.name}'!")
        if self.is_generic():
            raise ValueError(f"Cannot set file for generic assembly '{self.name}'!\n"
                           + f"It is generated automatically.")
        path = FsPath(path)
        if not path.exists():
            raise FileNotFoundError(f"File {path} does not exist!")
        interface = xc.fluka.interface
        with interface._locked_fedb(write=True):
            fedb = interface.fedb
            target = fedb / "assemblies" / f"{self.fedb_series}_{self.fedb_tag}.lbp"
            if path.resolve() != target.resolve():
                _atomic_copy(path, target)
            dct = self.to_dict()
            # Remove fluka_name for previously auto-generated material,
            # such that the material code can be re-generated
            if 'material' in dct and dct['material'] is not None and 'fluka_name' in dct['material'] \
            and dct['material']['fluka_name'] is not None and dct['material']['fluka_name'].startswith('XCOLL'):
                dct['material'].pop('fluka_name')
            meta = fedb / "metadata" / f'{self.fedb_series}_{self.fedb_tag}.lbp.json'
            _atomic_json_dump(dct, meta, indent=4, cls=xo.JEncoder)

    def populate_into_temp_fedb(self, fedb):
        fedb = FsPath(fedb).resolve()
        if not fedb.exists():
            raise ValueError(f"FEDB path {fedb} does not exist!")
        if self.is_generic():
            from xcoll.scattering_routines.fluka.generic_prototype import (
                _assembly_file, _inp_prot_file
            )

            inp_body_file, inp_tank_file = _inp_prot_file(fedb, self.fedb_tag, self.length,
                                                   self.material, self.width, self.height,
                                                   is_crystal = self.is_crystal,
                                                   bending_radius = self.bending_radius,
                                                   tip_thickness = self.tip_thickness,
                                                   tip_material = self.tip_material)

            for pro in self.prototypes:
                if pro.name.endswith('_B'):
                    pro._generic_file = inp_body_file
                elif pro.name.endswith('_T'):
                    pro._generic_file = inp_tank_file
                else:
                    raise ValueError(f"Generic assembly prototype '{pro.name}' has invalid name! "
                                   + "Expected to end with '_B' or '_T'.")
            self._generic_file = _assembly_file(fedb, self.fedb_tag, self.side)
        else:
            link = fedb / 'assemblies' / self.file.name
            if not link.exists():
                link.symlink_to(self.file)
        for prot in self.prototypes:
            prot.populate_into_temp_fedb(fedb)

    @property
    def prototypes(self):
        if not hasattr(self, '_prototypes'):
            if not self.file.exists():
                raise FileNotFoundError(f"File {self.file} not found!")
            prototypes = []
            prototype_found = False
            fedb_series = None
            fedb_tag = None
            # Try maximally 5 times to parse the assembly file (in case it's being written by another process)
            for i in range(5):
                success = True
                with self.file.open('r') as fid:
                    for line in fid:
                        if line.upper().startswith('PROTOTYPE'):
                            prototype_found = True
                            continue
                        if line.upper().startswith('FEDB_SERIES'):
                            if not prototype_found:
                                if i < 4:
                                    # Retry parsing the file
                                    success = False
                                    break
                                raise ValueError("Corrupt assembly file: FEDB_SERIES without PROTOTYPE.")
                            fedb_series = line.split()[1]
                        if line.upper().startswith('FEDB_TAG'):
                            if not prototype_found:
                                if i < 4:
                                    # Retry parsing the file
                                    success = False
                                    break
                                raise ValueError("Corrupt assembly file: FEDB_TAG without PROTOTYPE.")
                            fedb_tag = line.split()[1]
                        if fedb_series is not None and fedb_tag is not None:
                            prototypes.append(FlukaPrototype(fedb_series=fedb_series, fedb_tag=fedb_tag,
                                                            _allow_generic=True))
                            fedb_series = None
                            fedb_tag = None
                            prototype_found = False
                if success:
                    break
                else:
                    time.sleep(0.1)
            if prototype_found:
                raise ValueError("Corrupt assembly file: incomplete prototype definition.")
            self._prototypes = prototypes
        return self._prototypes

    @property
    def files(self):
        if self.file.exists():
            files = [self.file]
            for prot in self.prototypes:
                files += [prot.file]
            return files

    def check_file_valid(self, raise_error=True):
        if self._file_is_valid is None or self._file_is_valid == False:
            if self.file is None:
                self._file_is_valid = False
                if raise_error:
                    raise ValueError("Assembly has no file defined!")
                return self._file_is_valid
            self._file_is_valid = True
            prototype_found = False
            fedb_series = None
            fedb_tag = None
            ass_fedb_tag = None
            # Try maximally 5 times to parse the assembly file (in case it's being written by another process)
            for i in range(5):
                success = True
                with self.file.open('r') as fid:
                    for line in fid:
                        if line.upper().startswith('ASSEMBLY'):
                            if ass_fedb_tag:
                                self._file_is_valid = False
                                if raise_error:
                                    if i < 4:
                                        # Retry parsing the file
                                        success = False
                                        break
                                    raise ValueError("Corrupt assembly file: ASSEMBLY defined more than once.")
                            ass_fedb_tag = line.split()[1]
                            continue
                        if line.upper().startswith('PROTOTYPE'):
                            if ass_fedb_tag:
                                self._file_is_valid = False
                                if raise_error:
                                    if i < 4:
                                        # Retry parsing the file
                                        success = False
                                        break
                                    raise ValueError("Corrupt assembly file: PROTOTYPE after ASSEMBLY.")
                            prototype_found = True
                            continue
                        if line.upper().startswith('FEDB_SERIES'):
                            if fedb_series is not None:
                                self._file_is_valid = False
                                if raise_error:
                                    if i < 4:
                                        # Retry parsing the file
                                        success = False
                                        break
                                    raise ValueError("Corrupt assembly file: FEDB_SERIES defined more than once.")
                            if not prototype_found:
                                self._file_is_valid = False
                                if raise_error:
                                    if i < 4:
                                        # Retry parsing the file
                                        success = False
                                        break
                                    raise ValueError("Corrupt assembly file: FEDB_SERIES without PROTOTYPE.")
                            fedb_series = line.split()[1]
                        if line.upper().startswith('FEDB_TAG'):
                            if fedb_tag is not None:
                                self._file_is_valid = False
                                if raise_error:
                                    if i < 4:
                                        # Retry parsing the file
                                        success = False
                                        break
                                    raise ValueError("Corrupt assembly file: FEDB_TAG defined more than once.")
                            if not prototype_found:
                                self._file_is_valid = False
                                if raise_error:
                                    if i < 4:
                                        # Retry parsing the file
                                        success = False
                                        break
                                    raise ValueError("Corrupt assembly file: FEDB_TAG without PROTOTYPE.")
                            fedb_tag = line.split()[1]
                        if fedb_series is not None and fedb_tag is not None:
                            fedb_series = None
                            fedb_tag = None
                            prototype_found = False
                if not ass_fedb_tag:
                    self._file_is_valid = False
                    if raise_error:
                        if i < 4:
                            # Retry parsing the file
                            success = False
                        else:
                            raise ValueError("Corrupt assembly file: ASSEMBLY not defined.")
                if ass_fedb_tag != self.fedb_tag:
                    self._file_is_valid = False
                    if raise_error:
                        if i < 4:
                            # Retry parsing the file
                            success = False
                        else:
                            raise ValueError(f"Corrupt assembly file: ASSEMBLY {ass_fedb_tag} "
                                    + f"does not match {self.fedb_tag}. Please take note "
                                    + f"that the filename should match exactly, i.e. "
                                    + f"{self.fedb_series}_{self.fedb_tag}.lbp")
                if success:
                    break
                else:
                    time.sleep(0.1)
        return self._file_is_valid


class FlukaPrototypeAccessor:
    """This class is used to access the prototypes in the FEDB."""

    def __init__(self):
        self._type = 'Prototype'

    @property
    def _raw(self):
        return [(pro.fedb_series.lower(), pro.fedb_tag.lower(), pro)
                for pro in FlukaPrototype._registry
                if not isinstance(pro, FlukaAssembly)]

    def __repr__(self):
        return f"<FlukaPrototypeAccessor at {hex(id(self))} (use .show() to see the content)>"

    def __str__(self):
        res = []
        for ss, vv in self.ordered_data.items():
            res.append(f"FEDB Series: {ss}")
            for tt, pro in vv.items():
                if pro.is_broken:
                    continue
                res.append(f"    {tt:<16}: {pro}")
        res_broken = []
        for ss, vv in self.ordered_data.items():
            if any(pro.is_broken for pro in vv.values()):
                res_broken.append(f"FEDB Series: {ss}")
            for tt, pro in vv.items():
                if not pro.is_broken:
                    continue
                res_broken.append(f"    {tt:<16}: {pro}")
        if res_broken:
            res.append('')
            res.append('BROKEN:')
            res.append('')
            res += res_broken
        return "\n".join(res)

    def show(self):
        """Print the content of the FEDB."""
        print(self)

    @property
    def series(self):
        return {ss for ss, _, _ in self._raw}

    @property
    def tags(self):
        return {tt for _, tt, _ in self._raw}

    @property
    def data(self):
        return {f'{ss}_{tt}': pro for ss, tt, pro in self._raw}

    @property
    def ordered_data(self):
        return {
            ss: {tt: vv for xx, tt, vv in self._raw if xx == ss}
            for ss in self.series
        }

    def keys(self):
        f"""A set-like object providing a view on the {self._type.lower()} tags."""
        return self.data.keys()

    def values(self):
        f"""A set-like object providing a view on the {self._type.lower()[-1]}ies."""
        return self.data.values()

    def items(self):
        f"""A set-like object providing a view on the {self._type.lower()[-1]}ies and their tags."""
        return self.data.items()

    def __len__(self):
        return len(self.data)

    def __iter__(self):
        return iter(self.values().__iter__())

    def __iter__(self):
        super().__setattr__('_iter_data', iter(self.keys()))
        return self

    def __next__(self):
        try:
            name = next(self._iter_data)
        except StopIteration:
            raise StopIteration
        else:
            return self[name]

    def __contains__(self, val):
        val = val.lower()
        return val in self.data or val in self.series or val in self.tags

    def __getitem__(self, val):
        val = val.lower()
        # If val is the full specification (series_tag), return the prototype
        if val in self.data:
            return self.data[val]
        # If val is a series, return the prototypes in that series
        elif val in self.series or val == 'generic':   # Special case for Andre
            return FlukaSeriesAccessor(self._type, self.ordered_data, val)
        # If val is a tag and that tag is unique, return the prototype
        elif val in self.tags:
            this_data = [pro for ss, tt, pro in self._raw if tt == val]
            if len(this_data) > 1:
                raise KeyError(f"Tag '{val}' is not unique in the FEDB. "
                              + "Please specify the series as well.")
            else:
                return this_data[0]
        else:
            raise KeyError(f"{self._type} '{val}' not found in the FEDB.")


class FlukaAssemblyAccessor(FlukaPrototypeAccessor):
    """This class is used to access the assemblies in the FEDB."""

    def __init__(self):
        self._type = 'Assembly'

    @property
    def _raw(self):
        return [(pro.fedb_series.lower(), pro.fedb_tag.lower(), pro)
                for pro in FlukaPrototype._registry
                if isinstance(pro, FlukaAssembly)]


class FlukaSeriesAccessor:
    """This class is used to access the prototypes or assemblies in a specific series."""

    def __init__(self, type, data, series):
        self._type = type
        self._series = series
        if series == 'generic' and series not in data:
            self._series_data = {}
        else:
            self._series_data = data[series]

    def __repr__(self):
        return f"<FlukaSeriesAccessor at {hex(id(self))} (use .show() to see the content)>"

    def __str__(self):
        res = [f"FEDB Series: {self._series}"]
        for tt, pro in self._series_data.items():
            if pro.is_broken:
                continue
            res.append(f"    {tt:<16}: {pro}")
        res_broken = []
        for tt, pro in self._series_data.items():
            if not pro.is_broken:
                continue
            res_broken.append(f"    {tt:<16}: {pro}")
        if res_broken:
            res.append('')
            res.append('BROKEN:')
            res.append('')
            res += res_broken
        return "\n".join(res)

    def show(self):
        """Print the content of the FEDB series."""
        print(self)

    def keys(self):
        f"""A set-like object providing a view on the {self._type.lower()} tags."""
        return self._series_data.keys()

    def values(self):
        f"""A set-like object providing a view on the {self._type.lower()[-1]}ies."""
        return self._series_data.values()

    def items(self):
        f"""A set-like object providing a view on the {self._type.lower()[-1]}ies and their tags."""
        return self._series_data.items()

    def __len__(self):
        return len(self._series_data)

    def __iter__(self):
        return iter(self.values().__iter__())

    def __contains__(self, val):
        val = val.lower()
        return val in self._series_data

    def __getitem__(self, val):
        val = val.lower()
        # If val is a tag, return the prototype
        if val in self._series_data:
            return self._series_data[val]
        raise KeyError(f"{self._type} with tag '{val}' not found in series "
                     + f"'{self._series}'.")
