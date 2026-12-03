# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

"""
MAD-X style thick-lens Twiss file (TFS) and collimator settings of an xsuite line, for the FLUKA LineBuilder.

    table = twiss_table(line, colldb='CollDB.yaml', beam=1, sequence='LHCB1')
    settings = collimator_settings(table, 'CollDB.yaml', beam=1)
    add_collimator_columns(table, settings)      # optional
    write_tfs('twiss_b1.tfs', table)
    write_collgaps('collgaps_b1.dat', settings)

Conventions:
- One row per element: apertures left out, slices and consecutive drifts merged.
- S and the optics at the element exit (LineBuilder ref -1), or at the centre with s_ref='centre' (ref 0).
- bv_flag=-1: the line in reverse, as a MAD-X sequence with bv = -1 (e.g. LHCB2 from the beam-2 line).
- Dispersion and chromaticity with respect to pt, as MAD-X. Kickers have HKICK = -K0L, VKICK = K0SL.
- KEYWORD is not in the line: it is set from the xsuite type, the CollDB, and the LHC MAD-X class names
  (see `_keyword`); for other machines it can be wrong for drifts and multipoles.
- Collimator settings at the collimator centre, as the LineBuilder computes them.
"""

import re
import time
import warnings
import numpy as np
from collections import Counter

import xtrack as xt
from xtrack.particles import pdg


# Columns and header of the TFS file
COLUMNS = ['name', 'keyword', 's', 'l', 'angle', 'tilt', 'k0l', 'k0sl', 'k1l', 'k1sl', 'k2l', 'k2sl',
           'hkick', 'vkick', 'kick', 'x', 'y', 'px', 'py', 'betx', 'bety', 'alfx', 'alfy',
           'mux', 'muy', 'dx', 'dy', 'dpx', 'dpy']
STRING_COLUMNS = ['name', 'keyword']
COLLIMATOR_COLUMNS = ['id', 'halfgap', 'nsig', 'tilt1', 'tilt2', 'length']   # optional (add_collimator_columns):
                                                         # collimator settings; LENGTH is the CollDB length
SCALARS = {'TYPE': str, 'SEQUENCE': str, 'PARTICLE': str, 'MASS': float, 'CHARGE': float, 'ENERGY': float,
           'PC': float, 'GAMMA': float, 'EX': float, 'EY': float, 'SIGE': float, 'SIGT': float, 'NPART': float,
           'BV_FLAG': float, 'LENGTH': float, 'ALFA': float, 'Q1': float, 'Q2': float, 'DQ1': float, 'DQ2': float}

OPTICS = ['x', 'y', 'px', 'py', 'betx', 'bety', 'alfx', 'alfy', 'mux', 'muy', 'dx', 'dy', 'dpx', 'dpy']
DISPERSION = ['dx', 'dy', 'dpx', 'dpy']
STRENGTHS = ['angle', 'k0l', 'k0sl', 'k1l', 'k1sl', 'k2l', 'k2sl']
S_REF = {'exit': -1, 'centre': 0, 'entry': 1}            # LineBuilder `twiss_file ... ref`

# KEYWORD
TYPE_KEYWORD = {
    'Drift': 'DRIFT', 'Marker': 'MARKER', 'Bend': 'SBEND', 'RBend': 'RBEND', 'Quadrupole': 'QUADRUPOLE',
    'Sextupole': 'SEXTUPOLE', 'Octupole': 'OCTUPOLE', 'Multipole': 'MULTIPOLE', 'UniformSolenoid': 'SOLENOID',
    'Solenoid': 'SOLENOID', 'VariableSolenoid': 'SOLENOID', 'Cavity': 'RFCAVITY', 'CrabCavity': 'CRABCAVITY',
    'RFMultipole': 'RFMULTIPOLE', 'SRotation': 'SROTATION', 'YRotation': 'YROTATION', 'XRotation': 'XROTATION',
    'DipoleEdge': 'DIPEDGE', 'XYShift': 'TRANSLATION', 'Wire': 'WIRE',
}
DRIFT_CLASS_KEYWORDS = [                                 # MAD-X class of a drift -> KEYWORD, first match wins
    (('bpm', 'bptu', 'bptd'), 'MONITOR'),                # beam position monitors
    (('b', 'apw', 'vcz'),     'INSTRUMENT'),             # BPW, BPTQR, BTV, BCT, BSRT, BWS, BQS, APWL, VCZ, ...
    (('t', 'xrp'),            'COLLIMATOR'),             # collimators not in the CollDB: TAXS, TAXN, TCLM, XRP, ...
]
CLASS_KEYWORD_EXCEPTIONS = {                           # MAD-X classes that the prefix rules get wrong
    'bgvca003': 'PLACEHOLDER', 'bgvca004': 'PLACEHOLDER',   # beam gas vertex chambers (BGVCA001 is an INSTRUMENT)
}
SEPTUM_CLASSES = ('ms',)                                 # MSD, MSI septa (they carry a corrector calibration)
KICKERS = ['HKICKER', 'VKICKER', 'KICKER', 'TKICKER']


def twiss_table(line, *, s_ref='exit', colldb=None, beam=1, sequence=None, particle=None, bv_flag=1,
                nemitt_x=None, nemitt_y=None, sige=0., sigt=0., npart=0., verbose=True):
    """Twiss table for the LineBuilder: a dict with the SCALARS (upper case) and COLUMNS (lower case).
    The CollDB gives the COLLIMATOR rows and EX, EY. With bv_flag=-1 the line is reversed (xtrack's reverse=True)."""
    from ...colldb import CollimatorDatabase
    if s_ref not in S_REF:
        raise ValueError(f"Invalid s_ref '{s_ref}': use one of {list(S_REF)}!")
    if bv_flag not in [1, -1]:
        raise ValueError(f"Invalid bv_flag {bv_flag}: use 1 or -1!")
    reverse = bv_flag == -1
    collimators = set()
    if colldb is not None:
        if not isinstance(colldb, CollimatorDatabase):
            colldb = _read_colldb(colldb, beam)
        collimators = {name.lower() for name in colldb.collimator_names}
        nemitt_x = colldb.nemitt_x if nemitt_x is None else nemitt_x
        nemitt_y = colldb.nemitt_y if nemitt_y is None else nemitt_y
    if nemitt_x is None:
        raise ValueError("Need an emittance for EX and EY: give a CollDB or nemitt_x!")
    nemitt_y = nemitt_x if nemitt_y is None else nemitt_y

    t0 = time.time()
    tw = line.twiss4d(strengths=True, reverse=reverse)
    tt = line.get_table()
    magnets = ['Bend', 'RBend', 'Quadrupole']
    if not np.any(np.isin(tt.element_type, magnets) | np.isin(np.asarray(tt.parent_type, dtype=str), magnets)):
        raise ValueError("The line has no thick bends or quadrupoles: the LineBuilder needs a thick line!")
    rows = _rows(tt)                                     # first, last: indices in the line table
    first = np.array([rr['first'] for rr in rows])
    last = np.array([rr['last'] for rr in rows])
    s_start = np.asarray(tt.s_start)[first]
    s_end = np.asarray(tt.s_end)[last]
    if reverse:
        # The reversed Twiss has element i of the line at row n - 1 - i (n elements, then _end_point)
        n_elements = len(tt.name) - 1
        rows = rows[::-1]
        first, last = n_elements - 1 - last[::-1], n_elements - 1 - first[::-1]
        s_start, s_end = line.get_length() - s_end[::-1], line.get_length() - s_start[::-1]
    if np.any(np.asarray(tw.name)[first] != [tt.name[rr['last' if reverse else 'first']] for rr in rows]):
        raise RuntimeError("The rows do not match the Twiss table!")

    table = {}
    table['name'] = np.array([_madx_name(rr['name']) for rr in rows])
    table['keyword'] = _keywords(line, tt, rows, collimators)
    table['l'] = s_end - s_start
    table['s'] = {'exit': s_end, 'centre': (s_start + s_end) / 2, 'entry': s_start}[s_ref]

    # Optics
    idx = first if s_ref == 'entry' else last + 1        # exit (and zero-length elements at the centre): after it
    for col in OPTICS:
        table[col] = np.asarray(tw[col])[idx].copy()
    if s_ref == 'centre':
        _optics_at_centre(line, table, rows, reverse=reverse)
    for col in DISPERSION:
        table[col] /= tw.beta0

    # Strengths, summed over merged slices
    for col in STRENGTHS:
        cumsum = np.concatenate([[0.], np.cumsum(np.nan_to_num(np.asarray(tw[col], dtype=float)))])
        table[col] = cumsum[last + 1] - cumsum[first]
    tilt = np.asarray(tw.rot_s_rad)[first]
    table['tilt'] = np.where(np.abs(tilt) < 1e-15, 0., tilt)
    kicker = np.isin(table['keyword'], KICKERS)
    table['hkick'] = np.where(kicker, -table['k0l'], 0.)
    table['vkick'] = np.where(kicker, table['k0sl'], 0.)
    table['k0l'] = np.where(kicker, 0., table['k0l'])
    table['k0sl'] = np.where(kicker, 0., table['k0sl'])
    table['kick'] = np.zeros(len(rows))

    # Header
    ref = line.particle_ref
    mass = float(ref.mass0) / 1e9
    beta0, gamma0 = float(tw.beta0), float(tw.gamma0)
    table.update({
        'TYPE': 'TWISS', 'SEQUENCE': sequence or 'LINE', 'PARTICLE': particle or _madx_particle(ref),
        'MASS': mass, 'CHARGE': float(ref.q0), 'ENERGY': mass * gamma0, 'PC': float(tw.p0c) / 1e9,
        'GAMMA': gamma0, 'EX': nemitt_x / (beta0 * gamma0), 'EY': nemitt_y / (beta0 * gamma0),
        'SIGE': sige, 'SIGT': sigt, 'NPART': npart, 'BV_FLAG': float(bv_flag),
        'LENGTH': line.get_length(), 'ALFA': float(tw.momentum_compaction_factor),
        'Q1': float(tw.qx), 'Q2': float(tw.qy), 'DQ1': float(tw.dqx) / beta0, 'DQ2': float(tw.dqy) / beta0,
    })
    if verbose:
        counts = ', '.join(f"{kk} {nn}" for kk, nn in Counter(table['keyword']).most_common())
        print(f"Twiss table: {len(rows)} rows at the element {s_ref}, bv_flag {bv_flag}, Q1 = {tw.qx:.6f}, "
              f"Q2 = {tw.qy:.6f} ({time.time() - t0:.1f}s)\n  KEYWORD: {counts}")
    return table


def write_tfs(file, table, *, digits=10):
    """Write the table as MAD-X writes a TFS file (MAD-X uses 10 significant digits)."""
    width = max(18, digits + 8)
    num = lambda val: f'{float(val):.{digits}g}'
    lines = []
    for key, kind in SCALARS.items():
        val = table[key]
        if kind is str:
            lines.append(f'@ {key:<16} %{len(str(val)):02d}s "{str(val).upper()}"')
        else:
            lines.append(f'@ {key:<16} %le {num(val):>19}')
    names = table.get('columns', COLUMNS)
    is_string = [col in STRING_COLUMNS for col in names]
    lines.append(' '.join(['*'] + [f'{col.upper():<{width}}' if ss else f'{col.upper():>{width}}'
                                   for col, ss in zip(names, is_string)]) + ' ')
    lines.append(' '.join(['$'] + [f'{"%s":<{width}}' if ss else f'{"%le":>{width}}' for ss in is_string]) + ' ')
    columns = [table[col] for col in names]
    for ii in range(len(table['name'])):
        cells = [f'"{str(cc[ii]).upper()}"'.ljust(width) + ' ' if ss else f'{num(cc[ii]):>{width}}'
                 for cc, ss in zip(columns, is_string)]
        lines.append(' ' + ' '.join(cells))
    with open(file, 'w') as fid:
        fid.write('\n'.join(lines) + '\n')


def compare_tfs(file, reference):
    """Print the differences between two TFS files, element by element (matched by NAME, drifts left out)."""
    scal, tab = _read_tfs(file)
    scal_ref, ref = _read_tfs(reference)
    print(f"\nComparison with {reference}")
    for key in ['BV_FLAG', 'Q1', 'Q2', 'DQ1', 'DQ2', 'ALFA', 'LENGTH', 'EX', 'EY']:
        if key in scal and key in scal_ref:
            print(f"  @ {key:7s} {scal[key]: .10g}  reference {scal_ref[key]: .10g}")
    idx_ref = {nn: ii for ii, nn in enumerate(ref['NAME'])}
    not_drift = tab['KEYWORD'] != 'DRIFT'
    pairs = np.array([(ii, idx_ref[nn]) for ii, nn in enumerate(tab['NAME']) if not_drift[ii] and nn in idx_ref])
    only_here = [nn for ii, nn in enumerate(tab['NAME']) if not_drift[ii] and nn not in idx_ref]
    names = set(tab['NAME'])
    only_ref = dict(Counter(kk for nn, kk in zip(ref['NAME'], ref['KEYWORD']) if kk != 'DRIFT' and nn not in names))
    print(f"  rows: {len(tab['NAME'])} here, {len(ref['NAME'])} in the reference; "
          f"non-drift rows matched by name: {len(pairs)}")
    print(f"  non-drift rows only here: {len(only_here)} {only_here[:6]}")
    print(f"  non-drift rows only in the reference, by KEYWORD: {only_ref}")
    ii, jj = pairs[:, 0], pairs[:, 1]
    differ = tab['KEYWORD'][ii] != ref['KEYWORD'][jj]
    print(f"  KEYWORD differs for {differ.sum()} of {len(ii)} elements (here -> reference: count, e.g.)")
    groups = {}
    for nn, kk, kk_ref in zip(tab['NAME'][ii][differ], tab['KEYWORD'][ii][differ], ref['KEYWORD'][jj][differ]):
        groups.setdefault((kk, kk_ref), []).append(nn)
    for (kk, kk_ref), nn in sorted(groups.items(), key=lambda item: -len(item[1])):
        print(f"    {kk:12s} -> {kk_ref:12s} {len(nn):4d}  {nn[:5]}")
    print(f"  {'column':7s} {'max |diff|':>11s} {'median':>9s}  at")
    for col in [cc.upper() for cc in COLUMNS + COLLIMATOR_COLUMNS if cc not in STRING_COLUMNS]:
        if col not in tab or col not in ref:
            if col.lower() not in COLLIMATOR_COLUMNS:
                print(f"  {col:7s} not in both files")
            continue
        diff = np.abs(tab[col][ii] - ref[col][jj])
        kk = int(np.argmax(diff))
        print(f"  {col:7s} {diff[kk]:11.3e} {np.median(diff):9.1e}  {tab['NAME'][ii][kk]}")


def collimator_settings(table, colldb, *, beam=1, s_ref='exit', nemitt_x=None, nemitt_y=None):
    """Settings of the CollDB collimators in the line, at the collimator centre: a list of dicts, in line order.
    Inactive collimators get NSIG = 999 and the parking as HALFGAP; offsets and asymmetric jaws are left out."""
    from ...colldb import CollimatorDatabase
    if not isinstance(colldb, CollimatorDatabase):
        colldb = _read_colldb(colldb, beam)              # a CollDB file
    nemitt_x = colldb.nemitt_x if nemitt_x is None else nemitt_x
    nemitt_y = colldb.nemitt_y if nemitt_y is None else nemitt_y
    beta_gamma = table['PC'] / table['MASS']
    rows = {name.lower(): ii for ii, name in enumerate(table['name'])}
    names = sorted([nn for nn in colldb.collimator_names if nn.lower() in rows], key=lambda nn: rows[nn.lower()])
    missing = [nn for nn in colldb.collimator_names if nn.lower() not in rows]
    if missing:
        warnings.warn(f"Collimators of the CollDB not in the line (left out): {missing}")
    settings = []
    for ID, name in enumerate(names, start=1):
        coll = colldb[name]
        ii = rows[name.lower()]
        betx, bety = _beta_at_centre(table, ii, s_ref)
        sigx, sigy = np.sqrt(betx * nemitt_x / beta_gamma), np.sqrt(bety * nemitt_y / beta_gamma)
        angle = np.deg2rad(coll['angle'])
        sigma = np.sqrt((sigx * np.cos(angle))**2 + (sigy * np.sin(angle))**2)
        gap, jaw = _per_jaw(coll['gap']), _per_jaw(coll['jaw'], symmetric=True)
        side = {'left': 0, 'right': 1}.get(coll['side'])
        if not coll['active'] or (gap is None and jaw is None):
            nsig, halfgap = 999., coll['parking']
        elif jaw is not None:
            halfgap = abs(jaw[side]) if side is not None else (jaw[0] - jaw[1]) / 2
            nsig = halfgap / sigma
            if side is None and not np.isclose(jaw[0], -jaw[1]):
                warnings.warn(f"{name}: asymmetric jaws {jaw} written as the half gap {halfgap} (no offset).")
        else:
            nsig = gap[side] if side is not None else (gap[0] + gap[1]) / 2
            halfgap = nsig * sigma
            if side is None and gap[0] != gap[1]:
                warnings.warn(f"{name}: asymmetric gaps {gap} written as {nsig} sigma (no offset).")
        if np.any(np.asarray(coll['offset']) != 0):
            warnings.warn(f"{name}: offset {coll['offset']} left out (no offset column).")
        if abs(coll['length'] - table['l'][ii]) > 1e-4:
            warnings.warn(f"{name}: length {coll['length']} m in the CollDB but {table['l'][ii]} m in the line "
                          f"(LENGTH is the CollDB one).")
        tilt = np.deg2rad(_per_jaw(coll['tilt']) or [0., 0.])
        settings.append({'ID': ID, 'NAME': name.upper(), 'ANGLE': angle, 'BETAX': betx, 'BETAY': bety,
                         'HALFGAP': halfgap, 'MATERIAL': str(coll['material']).upper(), 'LENGTH': coll['length'],
                         'SIGX': sigx, 'SIGY': sigy, 'TILT1': tilt[0], 'TILT2': tilt[1], 'NSIG': nsig})
    return settings


def write_collgaps(file, settings):
    """Write collimator settings in the collgaps format (LineBuilder `collimators_settings`, FLUKA_builder --CollG)."""
    # No comment lines: the LineBuilder takes the first '#' line as the column header.
    lines = ['# ID NAME ANGLE[rad] BETAX[m] BETAY[m] HALFGAP[m] MATERIAL LENGTH[m] SIGX[m] SIGY[m] TILT1[rad] '
             'TILT2[rad] NSIG']
    for cc in settings:
        numbers = [f"{cc[key]:23.16e}" for key in ["ANGLE", "BETAX", "BETAY", "HALFGAP"]]
        numbers += [f"{cc['MATERIAL']:<6s}"]
        numbers += [f"{cc[key]:23.16e}" for key in ["LENGTH", "SIGX", "SIGY", "TILT1", "TILT2", "NSIG"]]
        lines.append(f"{int(cc['ID']):6d} {cc['NAME']:<20s} " + ' '.join(numbers))
    with open(file, 'w') as fid:
        fid.write('\n'.join(lines) + '\n')


def read_collgaps(file):
    """Collimator settings from a collgaps file (columns found by the '#' header line; units in [] dropped)."""
    settings, names = [], None
    with open(file) as fid:
        for line in fid:
            line = line.strip()
            if not line or line.startswith('*'):
                continue
            if line.startswith('#'):
                if names is None:
                    names = re.sub(r'\[[^\]]*\]', '', line[1:]).upper().split()
                continue
            values = dict(zip(names, line.split()))
            settings.append({key: (val if key in ['NAME', 'MATERIAL'] else float(val)) for key, val in values.items()})
    if names is None or not {'NAME', 'ANGLE', 'HALFGAP'} <= set(names):
        raise ValueError(f"{file} is not a collgaps file: no '#' header with NAME, ANGLE, HALFGAP!")
    return settings


def add_collimator_columns(table, settings):
    """Add the COLLIMATOR_COLUMNS to the table (0 on the other rows), and the jaw rotation as ANGLE on the
    collimator rows, as the LineBuilder does with a collimators_settings file."""
    rows = {name.upper(): ii for ii, name in enumerate(table['name'])}
    for col in COLLIMATOR_COLUMNS:
        table[col] = np.zeros(len(table['name']))
    missing = []
    for cc in settings:
        ii = rows.get(cc['NAME'].upper())
        if ii is None:
            missing.append(cc['NAME'])
            continue
        table['angle'][ii] = cc['ANGLE']
        for col in COLLIMATOR_COLUMNS:
            table[col][ii] = cc.get(col.upper(), 0.)
    if missing:
        warnings.warn(f"Collimators not in the line (left out): {missing}")
    table['columns'] = COLUMNS + COLLIMATOR_COLUMNS
    return table


def _per_jaw(value, symmetric=False):
    """A CollDB value as [left, right], or None. A single jaw position (symmetric=True) means +jaw and -jaw."""
    if value is None:
        return None
    if np.ndim(value) == 0:
        return [value, -value] if symmetric else [value, value]
    return list(value)


def _beta_at_centre(table, ii, s_ref):
    """Beta functions at the centre of row ii (a collimator: a drift for the optics), from the values at s_ref."""
    ds = {'exit': -0.5, 'centre': 0, 'entry': 0.5}[s_ref] * table['l'][ii]
    betas = []
    for plane in 'xy':
        beta, alfa = table[f'bet{plane}'][ii], table[f'alf{plane}'][ii]
        gamma = (1 + alfa**2) / beta
        betas.append(beta - 2 * ds * alfa + ds**2 * gamma)
    return betas

# Rows and KEYWORD
# ================

def _rows(tt):
    """Rows of the TFS file: [{'first', 'last', 'name', 'kind'}] over the line table, without apertures; the slices
    of an element and consecutive drifts are merged."""
    parents = list(tt.parent_name)
    sliced = {parent for parent in parents if parent is not None}
    rows = []
    for ii, (name, etype, parent) in enumerate(zip(tt.name, tt.element_type, parents)):
        if name == '_end_point' or etype == '' or etype.startswith('Limit'):
            continue
        marker = re.match(r'(.*)_(entry|exit)$', name)
        if etype == 'Marker' and marker and marker.group(1) in sliced:
            continue                                     # markers that xtrack adds around a sliced element
        if parent is not None:
            kind, name = 'slices', parent
        elif etype == 'Drift' and name.startswith('||drift'):
            kind = 'drift'
        else:
            kind = 'element'
        previous = rows[-1] if rows else None
        same_element = kind == 'slices' and previous and previous['kind'] == 'slices' and previous['name'] == name
        next_drift = kind == 'drift' and previous and previous['kind'] == 'drift'
        if same_element or next_drift:
            previous['last'] = ii
        else:
            rows.append({'first': ii, 'last': ii, 'name': name, 'kind': kind})
    return rows


def _madx_name(name):
    return re.sub(r'^\|\|drift_', 'drift_', name).replace('||', '')


def _keywords(line, tt, rows, collimators):
    """MAD-X KEYWORD of each row."""
    from ...beam_elements import block_classes
    xcoll_types = {cls.__name__ for cls in block_classes}
    knobs = _knob_targets(line)
    etypes, parent_types = list(tt.element_type), list(tt.parent_type)
    prototypes, isthick_all = list(tt.base_prototype), list(tt.isthick)
    keywords = []
    for rr in rows:
        ii = rr['first']
        etype, prototype, isthick = etypes[ii], prototypes[ii], bool(isthick_all[ii])
        try:
            element = line.env[rr['name']] if rr['kind'] == 'slices' else line[rr['name']]   # a view
        except Exception:
            element = None
        if rr['kind'] == 'slices':
            etype, isthick = parent_types[ii] or etype, True
            if prototype is None and element is not None:
                prototype = getattr(element, 'prototype', None)
        keywords.append(_keyword(rr, etype, prototype, isthick, element, knobs, collimators, xcoll_types))
    return np.array(keywords)


def _keyword(row, etype, prototype, isthick, element, knobs, collimators, xcoll_types):
    """KEYWORD of one row: COLLIMATOR for xcoll elements and CollDB collimators; for drifts and septa from the
    MAD-X class (LHC naming; never DRIFT, as the LineBuilder looks for no FEDB model of a DRIFT); for multipoles
    from their knobs; otherwise from the xsuite type."""
    prototype = None if prototype is None else str(prototype).lower()
    if etype in xcoll_types or row['name'].lower() in collimators:
        return 'COLLIMATOR'
    if etype == 'Multipole':
        if prototype is not None and prototype.startswith(SEPTUM_CLASSES):
            return 'TKICKER'
        return _multipole_keyword(row['name'], element, knobs, isthick)
    if etype in ['Drift', 'DriftSlice'] and row['kind'] != 'drift' and prototype is not None:
        if prototype in CLASS_KEYWORD_EXCEPTIONS:
            return CLASS_KEYWORD_EXCEPTIONS[prototype]
        for prefixes, keyword in DRIFT_CLASS_KEYWORDS:
            if prototype.startswith(prefixes):
                return keyword
        return 'PLACEHOLDER'
    return TYPE_KEYWORD.get(etype, etype.upper())


def _multipole_keyword(name, element, knobs, isthick):
    """KEYWORD of a multipole, from the strengths driven by knobs (or non-zero) and its corrector calibration."""
    driven = knobs.get(name)
    if not driven:
        driven = {(kind, order) for kind in ['knl', 'ksl']
                  for order, val in enumerate(np.asarray(getattr(element, kind, [0.]))) if val != 0}
    if any(order > 0 for _, order in driven):
        return 'MULTIPOLE'
    horizontal, vertical = ('knl', 0) in driven, ('ksl', 0) in driven
    if 'calib' not in (getattr(element, 'extra', None) or {}) and (horizontal or vertical or isthick):
        return 'TKICKER'                                 # kickers without a corrector calibration (MKD, MKI, ADT)
    if horizontal and vertical:
        return 'KICKER'
    if horizontal:
        return 'HKICKER'
    if vertical:
        return 'VKICKER'
    return 'MULTIPOLE'


def _knob_targets(line):
    """{element name: {('knl' or 'ksl', order)}}: the multipole strengths driven by knobs."""
    try:
        manager = line._xdeps_manager
    except Exception:
        manager = getattr(getattr(line, 'env', None), '_xdeps_manager', None)
    if manager is None:
        return {}
    targets = {}
    for target, _ in manager.dump():
        match = re.search(r"\['([^']+)'\]\.(knl|ksl)\[(\d+)\]", str(target))
        if match:
            targets.setdefault(match.group(1), set()).add((match.group(2), int(match.group(3))))
    return targets


# Optics at the element centre
# ============================

def _optics_at_centre(line, table, rows, reverse=False):
    """Optics at the centre of thick elements, on a copy of the line cut there (zero-length elements keep the values
    after the element, as MAD-X). Rectangular bends are moved to MAD-X's curved frame."""
    thick = table['l'] > 0
    s_centre = table['s'][thick]
    cut = line.copy(shallow=True)
    cut.cut_at_s(np.unique(line.get_length() - s_centre if reverse else s_centre), s_tol=1e-6)
    tw = cut.twiss4d(reverse=reverse)
    idx = np.searchsorted(tw.s, s_centre - 1e-7)
    if np.any(np.abs(tw.s[idx] - s_centre) > 1e-6):
        raise RuntimeError("Some element centres were not found after cutting the line!")
    for col in OPTICS:
        table[col][thick] = np.asarray(tw[col])[idx]
    for ii in np.flatnonzero(thick & (table['keyword'] == 'RBEND')):
        bend = line[rows[ii]['name']]
        model = getattr(bend, 'rbend_model', None)
        if model in ['straight-body', 'adaptive'] and not getattr(bend, 'rbend_compensate_sagitta', False):
            table['x'][ii] += -bend.rbend_shift if reverse else bend.rbend_shift    # x -> -x, px -> px
            table['px'][ii] += bend.rbend_angle_diff / 2
        elif model not in [None, 'curved-body']:
            warnings.warn(f"Rectangular bend {rows[ii]['name']} with rbend_model '{model}' and compensated "
                          f"sagitta: its centre values are in xtrack's frame.")


# Inputs
# ======

def _read_colldb(file, beam):
    """One beam of a CollDB, as read by xcoll."""
    from ...colldb import CollimatorDatabase
    reader = CollimatorDatabase.from_yaml if str(file).endswith(('.yaml', '.yml')) \
             else CollimatorDatabase.from_json
    try:
        return reader(file, beam=beam, ignore_crystals=False)
    except Exception:
        return reader(file, beam=beam, ignore_crystals=True)


def _madx_particle(particle_ref):
    """MAD-X name of the reference particle: PROTON, ANTIPROTON, ELECTRON, POSITRON, or ION (nuclei)."""
    pdg_id = int(np.atleast_1d(particle_ref.pdg_id)[0])
    charge = float(np.atleast_1d(particle_ref.q0)[0])
    if pdg_id == 0:                                      # no PDG id: from the mass and the charge
        mass = float(np.atleast_1d(particle_ref.mass0)[0])
        if abs(mass - xt.PROTON_MASS_EV) < 1e3:
            return 'PROTON' if charge > 0 else 'ANTIPROTON'
        if abs(mass - xt.ELECTRON_MASS_EV) < 1:
            return 'POSITRON' if charge > 0 else 'ELECTRON'
        return 'ION'
    for is_particle, name in [(pdg.is_proton, 'PROTON'), (pdg.is_antiproton, 'ANTIPROTON'),
                              (pdg.is_electron, 'ELECTRON'), (pdg.is_positron, 'POSITRON'), (pdg.is_ion, 'ION')]:
        if is_particle(pdg_id):
            return name
    return pdg.get_name_from_pdg_id(pdg_id, long_name=False, subscripts=False).upper()


def _read_tfs(file):
    """Scalars and columns of a TFS file."""
    scalars, names, types, rows = {}, [], [], []
    with open(file) as fid:
        for line in fid:
            if line.startswith('@'):
                _, key, kind, val = line.split(None, 3)
                scalars[key] = val.strip().strip('"') if kind.endswith('s') else float(val)
            elif line.startswith('*'):
                names = line.split()[1:]
            elif line.startswith('$'):
                types = line.split()[1:]
            elif line.strip():
                rows.append([tok.strip('"') for tok in re.findall(r'"[^"]*"|\S+', line)])
    columns = {}
    for ii, (name, kind) in enumerate(zip(names, types)):
        values = [row[ii] for row in rows]
        columns[name] = np.array(values) if kind == '%s' else np.array(values, dtype=float)
    return scalars, columns
