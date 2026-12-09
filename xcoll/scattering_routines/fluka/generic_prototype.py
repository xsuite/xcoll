# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2025.                 #
# ######################################### #

import atexit
import numpy as np

from .prototype import FlukaPrototype, FlukaAssembly
from ...compare import deep_equal


# TODO TODO TODO TODO TODO TODO TODO TODO TODO TODO TODO TODO TODO TODO TODO
#
# DOES NOT WORK WITH PARALLEL JOBS: Exit handler of one job will delete prototype
# as soon as finished, even if other job still running...
#
# TODO TODO TODO TODO TODO TODO TODO TODO TODO TODO TODO TODO TODO TODO TODO
# def exit_handler():
#     """Remove generic assemblies on exit."""
#     for assembly in FlukaPrototype._registry:
#         if isinstance(assembly, FlukaAssembly) \
#         and assembly.fedb_series == 'generic':
#             if len(assembly.elements) == 0:
#                 print(f"Deleting generic FlukaAssembly {assembly.fedb_tag}...")
#                 assembly.delete()
#     # If there are broken assemblies, there might be prototypes left
#     for prototype in FlukaPrototype._registry:
#         if isinstance(prototype, FlukaPrototype) \
#         and prototype.fedb_series == 'generic':
#             if len(prototype.elements) == 0:
#                 print(f"Deleting generic FlukaPrototype {prototype.fedb_tag}...")
#                 prototype.delete()
# atexit.register(exit_handler)


_generic_required_fields = ['material', 'length']
_generic_optional_fields = {'side': 'both', 'width': 0.25, 'height': 0.25,
                            'tip_thickness': None, 'tip_material': None}
_generic_crystal_required_fields = ['material', 'length', 'bending_radius']
_generic_crystal_optional_fields = {'side': 'left', 'width': 0.02,
                                    'height': 0.05}


def create_generic_assembly(**kwargs):
    _validate_kwargs(kwargs)
    # Check if the assembly already exists
    for prototype in FlukaPrototype._registry:
        if not isinstance(prototype, FlukaAssembly):
            continue
        if prototype.fedb_series == 'generic':
            found = True
            for field in _generic_required_fields:
                if not(deep_equal(kwargs[field], getattr(prototype, field))):
                    found = False
                    break
            for field in _generic_optional_fields.keys():
                if field in kwargs:
                    if not(deep_equal(kwargs[field], getattr(prototype, field))):
                        found = False
                        break
            if kwargs['is_crystal']:
                for field in _generic_crystal_required_fields:
                    if not(deep_equal(kwargs[field], getattr(prototype, field))):
                        found = False
                        break
                for field in _generic_crystal_optional_fields.keys():
                    if field in kwargs:
                        if not(deep_equal(kwargs[field], getattr(prototype, field))):
                            found = False
                            break
            if found and prototype.exists():
                return prototype
    # Get an ID
    existing_ids = [int(p.fedb_tag[3:]) for p in FlukaPrototype._registry
                    if p.fedb_series == 'generic' and isinstance(p, FlukaAssembly)]
    max_id = max(existing_ids) if existing_ids else 0
    new_id = min(set(range(max_id+2)) - set(existing_ids))
    fedb_series = 'generic'
    fedb_tag = f'GEN{new_id:03d}'
    # Create the objects
    tank = FlukaPrototype(fedb_series, f'{fedb_tag}_T', _allow_generic=True)
    kwargs_body = kwargs.copy()
    kwargs_body.pop('side')
    body = FlukaPrototype(fedb_series, f'{fedb_tag}_B', _allow_generic=True, **kwargs_body)
    assm = FlukaAssembly(fedb_series, fedb_tag, _allow_generic=True, **kwargs)
    assm._prototypes = [tank, body]
    return assm


def _validate_kwargs(kwargs):
    kwargs.setdefault('is_crystal', False)
    from ...materials import _resolve_material
    kwargs['material'] = _resolve_material(kwargs['material'], ref='fluka', allow_none=False)
    if kwargs['is_crystal']:
        for field in _generic_crystal_required_fields:
            if field not in kwargs or kwargs[field] is None:
                raise ValueError(f"Need to provide {field}!")
        for field, opt_value in _generic_crystal_optional_fields.items():
            if field not in kwargs or kwargs[field] is None:
                kwargs[field] = opt_value
    else:
        for field in _generic_required_fields:
            if field not in kwargs or kwargs[field] is None:
                raise ValueError(f"Need to provide {field}!")
        for field, opt_value in _generic_optional_fields.items():
            if field not in kwargs or kwargs[field] is None:
                kwargs[field] = opt_value
    # The CollimatorDatabase defaults the width and height to zero, which would give a jaw without volume
    defaults = _generic_crystal_optional_fields if kwargs['is_crystal'] else _generic_optional_fields
    for field in ['width', 'height']:
        if kwargs[field] == 0:
            kwargs[field] = defaults[field]
    if kwargs.get('side') not in ['both', 'left', 'right']:
        raise ValueError(f"Side must be 'both', 'left' or 'right', but got {kwargs.get('side')}!")
    if kwargs['width'] > 0.25:
        kwargs['width'] = 0.25
    if kwargs['height'] > 0.25:
        kwargs['height'] = 0.25
    kwargs.pop('fedb_series', None) # fedb_series is always 'generic'
    kwargs.pop('fedb_tag', None)    # fedb_tag is always 'GENnnn'
    kwargs.pop('angle', None)
    kwargs.pop('angle_deg', None)
    kwargs['angle_rad'] = 0         # Only horizontal assembly (angle will be provided by LineBuilder)


def _assembly_file(fedb, fedb_tag, side, **kwargs):
    template_assembly = f"""\
# --------------------------------------------------------------------------------------------------------------
PROTOTYPE       {fedb_tag}_T
# --------------------------------------------------------------------------------------------------------------
# prototype of the tank:
FEDB_TAG        {fedb_tag}_T                # tag in the fedb (for the name of the file)
FEDB_SERIES     generic                # series of the fedb (for the name of the file)
# this rot-defi is only for local use:
ROT-DEFI         0.0       0.0       0.0     100.0   -3000.0    1000.0 proto
#
# --------------------------------------------------------------------------------------------------------------
PROTOTYPE       {fedb_tag}_B
# --------------------------------------------------------------------------------------------------------------
# prototype of the jaw:
FEDB_TAG        {fedb_tag}_B                # tag in the fedb (for the name of the file)
FEDB_SERIES     generic                # series of the fedb (for the name of the file)
# this rot-defi is only for local use:
ROT-DEFI         0.0       0.0       0.0       0.0   -3000.0    1000.0 proto
#
#
#
# --------------------------------------------------------------------------------------------------------------
ASSEMBLY        {fedb_tag}
# --------------------------------------------------------------------------------------------------------------
#
# needed bodies:
#           rename      rotname     name_in_file fedb_series fedb_tag    index
BODY        CONTAINO    CONTAINO    {fedb_tag}_T     generic     {fedb_tag}_T    1
BODY        CONTAINI    CONTAINO    {fedb_tag}_I     generic     {fedb_tag}_T    1"""
    if side in [None, 'both', 'left']:
        template_assembly += f"""
* jaw on positive x:
BODY        JAW_POS     JAW_POS     {fedb_tag}_B     generic     {fedb_tag}_B    1"""
    if side in [None, 'both', 'right']:
        template_assembly += f"""
* jaw on negative x:
BODY        JAW_NEG     JAW_NEG     {fedb_tag}_B     generic     {fedb_tag}_B    1"""
    template_assembly += f"""
#
# define regions:
#           rename      material    rotbody     defition
REGION      *           EXTERNAL    *           -CONTAINO
* tank:
REGION      TANK        LATTICE     CONTAINO    +CONTAINO -CONTAINI
* vacuum between jaws:"""
    subtract_jaws = ''
    if side in [None, 'both', 'left']:
        subtract_jaws += ' -JAW_POS'
    if side in [None, 'both', 'right']:
        subtract_jaws += ' -JAW_NEG'
    template_assembly += f"""
REGION      INNERVAC    VACUUM      *           +CONTAINI{subtract_jaws}"""
    if side in [None, 'both', 'left']:
        template_assembly += f"""
* jaw on positive x:
REGION      JAW_POS     LATTICE     JAW_POS     +JAW_POS"""
    if side in [None, 'both', 'right']:
        template_assembly += f"""
* jaw on negative x:
REGION      JAW_NEG     LATTICE     JAW_NEG     +JAW_NEG"""
    template_assembly += f"""
#
ROT-DEFI             0.0         0.0         0.0         0.0         0.0         0.0 CONTAINO"""
    if side in [None, 'both', 'left']:
        template_assembly += f"""
ROT-DEFI             0.0         0.0         0.0         0.0         0.0         0.0 JAW_POS"""
    if side in [None, 'both', 'right']:
        template_assembly += f"""
* rotate by 180 deg the negative jaw:
ROT-DEFI           300.0         0.0       180.0         0.0         0.0         0.0 JAW_NEG
"""
    return _write_file(fedb, "assemblies", f"generic_{fedb_tag}.lbp",
                       template_assembly)


def _inp_prot_file(fedb, fedb_tag, length, material, width, height, **kwargs):
    bodies_start =f"""\
TITLE
Test element
GLOBAL                                         1.0       1.0
DEFAULTS                                                              NEW-DEFA
BEAM
BEAMPOS
GEOBEGIN                                                              COMBNAME
    0    0
* Black body
SPH blkbody    0.0 0.0 0.0 10000000.0
* Void sphere
SPH void       0.0 0.0 0.0 100000.0
* Bodies from the include file
* START_CUT_BODIES
"""
    bodies_end =f"""\
* END_CUT_BODIES
END
* Black hole
BLKBODY      5 +blkbody -void
* Void around
VOID         5 +void -TCP_BODY
"""
    region_start = f"""\
END
* Black hole
BLKBODY      5 +blkbody -void
* Void around
VOID         5 +void -TCP_BODY
* Region from the include file
* START_CUT_REGIONS
"""
    region_end = f"""\
* END_CUT_REGIONS
"""
    mat_start = f"""\
ASSIGNMA    BLCKHOLE   BLKBODY
ASSIGNMA      VACUUM      VOID
#include ../materials/materials.inp
* START_CUT_MATERIALS
"""
    mat_end = f"""\
* END_CUT_MATERIALS
"""
    # end needed to have a complete fluka inp (for flair)
    end_template = f"""\
RANDOMIZ         1.0
START
STOP
"""

    if kwargs["is_crystal"]:
        body, tank = _crystal_body(fedb_tag, length, kwargs['bending_radius'],
                                   width, height)
        body_region, tank_region = _crystal_region(fedb_tag)
        body_mat, tank_mat = _crystal_material(fedb_tag, material)
    else:
        body, tank = _body(fedb_tag, length, width, height,
                           kwargs.get('tip_thickness'))
        body_region, tank_region = _region(fedb_tag, kwargs.get('tip_thickness'))
        body_mat, tank_mat = _material(fedb_tag, material,
                                       kwargs.get('tip_material'))

    inp_body  = bodies_start + body + bodies_end
    inp_body += region_start + body_region + region_end
    inp_body += mat_start + body_mat + mat_end
    inp_body += end_template

    inp_tank = bodies_start + tank + bodies_end
    inp_tank += region_start + tank_region + region_end
    inp_tank += mat_start + tank_mat + mat_end
    inp_tank += end_template

    body_file = _write_file(fedb, "prototypes", f"generic_{fedb_tag}_B.inp",
                            inp_body)
    tank_file = _write_file(fedb, "prototypes", f"generic_{fedb_tag}_T.inp",
                            inp_tank)

    return body_file, tank_file


def _body(fedb_tag, length, width, height, tip_thickness=None):
    template_body = f"""\
*
RPP {fedb_tag}_B   0.0 {100*width} -{100*height/2} {100*height/2} -{length*100/2} {length*100/2}
*
"""
    if tip_thickness:
        template_body += f"""\
YZP   tip      {tip_thickness*100}
"""
    # Tank body should fit in blackhole (0.8m x 0.8m) for any angle, so maximally 0.8*sqrt(2)/2 = 0.565 for each side
    template_tank = f"""\
RPP {fedb_tag}_T  -50 50 -50 50 -{length*100/2 + 5} {length*100/2 + 5}
RPP {fedb_tag}_I  -50 50 -50 50 -{length*100/2 + 5} {length*100/2 + 5}
* For BB, need less margin!
*RPP {fedb_tag}_T  -28 28 -28 28 -{length*100/2 + 1e-12} {length*100/2 + 1e-12}
*RPP {fedb_tag}_I  -28 28 -28 28 -{length*100/2 + 1e-12} {length*100/2 + 1e-12}
"""

    return template_body, template_tank


def _region(fedb_tag, tip_thickness=None):
    if tip_thickness:
        template_body_reg = f"""\
{fedb_tag}_B     5 +{fedb_tag}_B -tip
{fedb_tag}_C     5 +{fedb_tag}_B +tip
"""
    else:
        template_body_reg = f"""\
{fedb_tag}_B     5 +{fedb_tag}_B
"""
    template_tank_reg = f"""\
{fedb_tag}_T     5 +{fedb_tag}_T -{fedb_tag}_I
{fedb_tag}_I     5 +{fedb_tag}_I
"""

    return template_body_reg, template_tank_reg


def _material(fedb_tag, material, tip_material=None):
    template_body_mat = f"""\
* ..+....1....+....2....+....3....+....4....+....5....+....6....+....7..
ASSIGNMA    {material.fluka_name:>8}  {fedb_tag:>6}_B
"""
    # import ipdb; ipdb.set_trace()
    if tip_material:
        template_body_mat += f"""\
ASSIGNMA    {tip_material.fluka_name:>8}  {fedb_tag:>6}_C
"""

    template_tank_mat = f"""\
* ..+....1....+....2....+....3....+....4....+....5....+....6....+....7..
ASSIGNMA      VACUUM  {fedb_tag:>6}_T
ASSIGNMA      VACUUM  {fedb_tag:>6}_I
"""

    return template_body_mat, template_tank_mat


def _crystal_body(fedb_tag, length, bending_radius, width, height):
    template_body = f"""\
RPP {fedb_tag}_B   0.0 {width*(100+10)} -{height*(100+10)/2} {height*(100+10)/2} -{length*(100+20)} {length*(100+20)}
YCC {fedb_tag}Z1  0.0 {bending_radius*100} {bending_radius*100}
YCC {fedb_tag}Z2  0.0 {bending_radius*100} {bending_radius*100-width*100}
PLA {fedb_tag}P1  1.0 0.0 {np.cos(length/bending_radius)/np.sin(length/bending_radius)} {bending_radius*100} 0.0 0.0
XYP {fedb_tag}P2  0.0
"""
    template_tank = f"""\
RPP {fedb_tag}_T  -28 28 -28 28 -{length*(100+20)/2 + 5} {length*(100+20)/2 + 5}
RPP {fedb_tag}_I  -28 28 -28 28 -{length*(100+20)/2 + 5} {length*(100+20)/2 + 5}
"""

    return template_body, template_tank


def _crystal_region(fedb_tag):
    template_body_reg = f"""\
{fedb_tag}_B     5 | +{fedb_tag}_B +{fedb_tag}Z1 -{fedb_tag}Z2 +{fedb_tag}P1 - {fedb_tag}P2
{fedb_tag}B2     5 | +{fedb_tag}_B +{fedb_tag}Z2
                   | +{fedb_tag}_B -{fedb_tag}Z1
                   | +{fedb_tag}_B -{fedb_tag}P1
                   | +{fedb_tag}_B +{fedb_tag}P2 -{fedb_tag}Z2
"""
    template_tank_reg = f"""\
{fedb_tag}_T     5 | +{fedb_tag}_T -{fedb_tag}_I
{fedb_tag}_I     5 | +{fedb_tag}_I
"""

    return template_body_reg, template_tank_reg


def _crystal_material(fedb_tag, material):
    mat = material.fluka_name
    template_body_mat = f"""\
* ..+....1....+....2....+....3....+....4....+....5....+....6....+....7..
ASSIGNMA    {mat:>8}  {fedb_tag:>6}_B
ASSIGNMA      VACUUM  {fedb_tag:>6}B2
"""

    template_tank_mat = f"""\
* ..+....1....+....2....+....3....+....4....+....5....+....6....+....7..
ASSIGNMA      VACUUM  {fedb_tag:>6}_T
ASSIGNMA      VACUUM  {fedb_tag:>6}_I
"""

    return template_body_mat, template_tank_mat


def _write_file(fedb, directory, filename, content):
    path = fedb / directory / filename
    with path.open('w') as fid:
        fid.write(content)
    return path
