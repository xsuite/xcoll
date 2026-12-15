# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2025                  #
# ######################################### #

import json
import numpy as np

from xtrack.particles.pdg import get_properties_from_pdg_id, is_proton, is_ion

from ...materials import RefMaterial
try:
    from xaux import FsPath  # TODO: once xaux is in Xsuite keep only this
except (ImportError, ModuleNotFoundError):
    from ...xaux import FsPath


_header_start = "! ** XCOLL START  **"
_header_stop  = "! ** XCOLL END  **"


def create_bdsim_config_file(element_dict, particle_ref, physics_list=None, extra_opts=[],
                             extra_input=[], verbose=True, _all_black=False, cwd=None,
                             **kwargs):
    momentum = int(np.ceil((particle_ref.p0c[0] + 1) / 1.e9))  # in GeV
    pdg_id = particle_ref.pdg_id[0]
    if pdg_id is None or pdg_id == 0:
        raise ValueError('particle_ref must have a valid pdg_id')
    particle = pdg_id
    if is_proton(pdg_id):
        particle = '"proton"'
    elif is_ion(pdg_id):
        _, A, Z, _ = get_properties_from_pdg_id(pdg_id)
        q0 = particle_ref.q0
        if not np.isclose(Z, q0):
            if verbose:
                print("Warning: particle_ref is a partially stripped ion.")
        particle = f'"ion {A} {Z} {int(round(float(q0)))}"'
    else:
        particle = f'"{pdg_id}"'   # Need quoted strings
    gmad = [f"beam, particle={particle}, momentum={momentum}*GeV;"]
    from ...beam_elements import BdsimCrystal
    # Only crystals that are actually used (e.g. inactive crystals from a
    # collimator database have no jaw and are just drifted)
    has_crystals = any(isinstance(el, BdsimCrystal) and el._should_track()
                       for el in element_dict.values())
    if physics_list is None and has_crystals:
        # Crystals (G4ChannelingFastSimModel) need channeling physics with fast
        # simulation. The physics list is global, so it is used in all elements.
        # We use the 'regular' variant (FTFP_BERT with its standard EM physics):
        # 'completechannellingfastsim' replaces the EM physics everywhere by an
        # option-4 variant, which made tracking through a 1 m tungsten
        # collimator at 6.8 TeV ~200x slower (3 s instead of 14 ms per proton).
        physics_list = "completechannellingfastsimregular"
        if is_ion(pdg_id):
            # Add electromagnetic dissociation, as in the ion physics list below
            physics_list += "emd"
        if verbose:
            print(f"Crystals present: using physics list '{physics_list}'.")
    elif has_crystals and 'fastsim' not in physics_list.lower():
        print(f"Warning: crystals present, but physics list '{physics_list}' does "
              + "not contain 'fastsim': channelling will not be simulated!")
    if physics_list is None:
        if is_ion(pdg_id):
            # physics_list = "em ftfp_bert hadronic_elastic decay neutron_tracking_cut em_extra ion stopping ion_em_dissociation"                  
            physics_list = "em decay hadronic_elastic ftfp_bert stopping neutron_tracking_cut ion ion_em_dissociation"
        else:
            # This is the same as g4FTFP_BERT (verified with option, physicsVerbose=1;)
            # physics_list = "em ftfp_bert hadronic_elastic decay neutron_tracking_cut em_extra ion"
            physics_list = 'g4FTFP_BERT'
    gmad.append(f'option, physicsList="{physics_list}";')
    # The BDSIM link stops particles at the end of each element with terminator
    # boxes, which rely on BDSIM's cuts-and-limits physics process. The complete
    # physics lists (e.g. the channeling ones) only include that process when
    # minimumKineticEnergy > 0; without it, particles leak into the next link
    # elements. The link applies its own (much higher) energy cut on new tracks
    # (relative_energy_cut), so a negligible value is enough here.
    all_opts = extra_opts if hasattr(extra_opts, '__iter__') and not isinstance(extra_opts, str) \
               else [extra_opts]
    if not any('minimumkineticenergy' in str(oo).lower() for oo in all_opts):
        gmad.append('option, minimumKineticEnergy=1*keV;')
    if _all_black:
        gmad.append('option, collimatorsAreInfiniteAbsorbers=1;')
    gmad.append('')
    if extra_opts:
        if hasattr(extra_opts, '__iter__') and not isinstance(extra_opts, str):
            gmad.extend(extra_opts)
        else:
            gmad.append(extra_opts)
        gmad.append('')
    gmad.extend(generate_material_definitions(element_dict, verbose=verbose))
    if extra_input:
        if hasattr(extra_input, '__iter__') and not isinstance(extra_input, str):
            gmad.extend(extra_input)
        else:
            gmad.append(extra_input)
    if cwd is None:
        cwd = FsPath.cwd()
    input_file = FsPath(cwd / 'geant4_input.gmad').resolve()
    with open(input_file, 'w') as fp:
        fp.write('\n'.join([*_generate_xcoll_header(element_dict), *gmad]))
    return input_file, kwargs


def generate_material_definitions(element_dict, verbose=True):
    from ...beam_elements import Geant4CollimatorTip, BdsimElement
    code = []
    for name, el in element_dict.items():
        if isinstance(el, BdsimElement) and el.material is None:
            # Generic element without xcoll material (a BDSIM material, if any,
            # is given directly in bdsim_params)
            continue
        all_mat = [el.material]
        if isinstance(el, Geant4CollimatorTip):
            all_mat.append(el.tip_material)
        for mat in all_mat:
            if mat is None:
                raise ValueError(f"Material not set for element {name}!")
            elif not isinstance(mat, RefMaterial):
                if mat.geant4_name is None:
                    mat._generate_geant4_code()
                if mat._generated_geant4_code is not None \
                and mat._generated_geant4_code not in code:
                    code.append(mat._generated_geant4_code)
            # Verify that material has a Geant4 name (after possible generation)
            if mat.geant4_name is None:
                raise ValueError(f"Material for element {name} has no Geant4 name!")
        if verbose:
            mats = [m.geant4_name for m in all_mat]
            if len(mats) == 1:
                print(f"Element {name} (id {el.geant4_id}) uses material {mats[0]}")
            else:
                print(f"Element {name} (id {el.geant4_id}) uses materials {mats}")
    code.append('')
    return code


def get_collimators_from_input_file(input_file):
    with open(input_file, 'r') as fp:
        data = fp.read()
    if _header_start not in data or _header_stop not in data:
        raise ValueError("No Xcoll header found in input file. Regenerate input file!")
    commented_dict = data.split(_header_start)[1].split(_header_stop)[0].split('\n')[1:-1]
    cleaned_dict = "".join([val[3:] for val in commented_dict])
    return json.loads(cleaned_dict)


def _generate_xcoll_header(element_dict):
    header = ["!  DO NOT CHANGE THIS HEADER", _header_start, "!  {"]
    for kk, el in element_dict.items():
        header.append(f'!  "{kk}": ' + json.dumps(el._bdsim_header()) + ',')
    if len(header) > 3:
        header[-1] = header[-1][:-1]  # remove last comma
    header.append("!  }")
    header.append(_header_stop)
    header.append('')
    return header
