# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2024.                 #
# ######################################### #

import json
import pytest
from pathlib import Path
from textwrap import indent

import xcoll as xc


path = Path(__file__).parent / 'data'


@pytest.mark.xcother
def test_per_jaw_settings(tmp_path):
    data = {'nemitt_x': 3.5e-6, 'nemitt_y': 3.5e-6,
            'families': {'f': {'length': 0.3, 'jaw_L': 0.075, 'jaw_R': -0.075}},
            'collimators': {'a': {'family': 'f', 'angle_L': -89.99, 'angle_R': 0},
                            'b': {'family': 'f', 'jaw_R': -0.02,
                                  'angle_L_rad': 0, 'angle_R_deg': 45},
                            'c': {'gap_L': 5, 'gap_R': -6, 'tilt_R_rad': 0.001}}}
    file = tmp_path / 'collimators.json'
    file.write_text(json.dumps(data))
    db = xc.CollimatorDatabase.from_json(file)
    assert db['a']['jaw'] == [0.075, -0.075]
    assert db['a']['angle'] == [-89.99, 0]
    assert db['b']['jaw'] == [None, -0.02]
    assert db['b']['angle'] == [0, 45]
    assert db['c']['gap'] == [5, -6]
    assert db['c']['tilt'] == [0, 0.001]
    saved = db.to_dict()
    assert saved['collimators']['a']['angle_deg'] == [-89.99, 0]
    assert saved['collimators']['b']['jaw'] == [None, -0.02]
    assert xc.CollimatorDatabase.from_dict(saved).to_dict() == saved


@pytest.mark.xcother
def test_per_jaw_yaml_override(tmp_path):
    file = tmp_path / 'collimators.yaml'
    file.write_text("""
    nemitt_x: 3.5e-6
    nemitt_y: 3.5e-6
    families:
      - &F {jaw: 0.03, angle_deg: 15}
    collimators:
      a: {<<: *F, jaw_L: 0.02, jaw_R: -0.01, angle_R_rad: 0.7853981633974483}
    """)
    db = xc.CollimatorDatabase.from_yaml(file)
    saved = db.to_dict()['collimators']['a']
    assert saved['jaw'] == [0.02, -0.01]
    assert saved['angle_deg'] == pytest.approx([0, 45])


@pytest.mark.xcother
def test_per_jaw_yaml_family_overrides(tmp_path):
    file = tmp_path / 'collimators.yaml'
    file.write_text("""
    nemitt_x: 3.5e-6
    nemitt_y: 3.5e-6
    families:
      - &Base {jaw_L: 0.04, jaw_R: -0.03, Angle: 15}
      - &Pair {<<: *Base, jaw: 0.02, angle_R_deg: 30}
      - &Side {<<: *Base, jaw_R: -0.01}
    collimators:
      a: {<<: *Pair}
      b: {<<: *Side}
      c: {<<: *Pair, angle: 0}
    """)
    db = xc.CollimatorDatabase.from_yaml(file)
    assert db['base']['jaw'] == [0.04, -0.03]
    assert db['a']['jaw'] == db['pair']['jaw'] == 0.02
    assert db['a']['angle'] == db['pair']['angle'] == [0, 30]
    assert db['b']['jaw'] == db['side']['jaw'] == [None, -0.01]
    assert db['b']['angle'] == 15
    assert db.to_dict()['collimators']['c']['angle_deg'] == 0


@pytest.mark.xcother
@pytest.mark.parametrize('settings', [
    'angle: 0, jaw_l: 0.01, <<: *Base',
    '<<: *Base, angle: 0, jaw_l: 0.01',
])
def test_yaml_mixed_case_merge_order(tmp_path, settings):
    file = tmp_path / 'collimators.yaml'
    file.write_text(f"""
    nemitt_x: 3.5e-6
    nemitt_y: 3.5e-6
    families:
      - &Root {{angle: 10, jaw_l: 0.04}}
      - &Base {{<<: *Root, Angle: 15, jaw_L: 0.03}}
      - &Child {{{settings}}}
    collimators:
      direct: {{{settings}}}
      inherited: {{<<: *Child}}
    """)
    db = xc.CollimatorDatabase.from_yaml(file)
    assert db['base']['angle'] == 15
    for name in ('direct', 'child', 'inherited'):
        assert db[name]['angle'] == 0
        assert db[name]['jaw'] == [0.01, None]
    saved = db.to_dict()
    assert saved['collimators']['direct']['angle_deg'] == 0
    assert saved['families']['child']['jaw'] == [0.01, None]


@pytest.mark.xcother
@pytest.mark.parametrize('b1, b2', [('b1', 'b2'), ('B1', 'B2')])
def test_yaml_beam_keys_preserve_family_overrides(tmp_path, b1, b2):
    file = tmp_path / 'collimators.yaml'
    file.write_text(f"""
    nemitt_x: 3.5e-6
    nemitt_y: 3.5e-6
    families:
      - &Root {{angle: 10, jaw_l: 0.04}}
      - &Base {{<<: *Root, Angle: 15, jaw_L: 0.03}}
    collimators:
      {b1}:
        Direct: {{angle: 0, jaw_l: 0.01, <<: *Base}}
      {b2}:
        Other: {{<<: *Base}}
    """)
    first = xc.CollimatorDatabase.from_yaml(file, beam=1)
    assert first.collimator_names == ['direct']
    assert first['direct']['family'] == 'base'
    assert first['direct']['jaw'] == [0.01, None]
    assert first.to_dict()['collimators']['direct']['angle_deg'] == 0
    second = xc.CollimatorDatabase.from_yaml(file, beam='B2')
    assert second.collimator_names == ['other']
    assert second['other']['angle'] == 15
    assert second['other']['jaw'] == [0.03, None]
    with pytest.raises(ValueError, match='Need to specify a beam'):
        xc.CollimatorDatabase.from_yaml(file)


@pytest.mark.xcother
@pytest.mark.parametrize('second_beam', [
    '*B1',
    '{<<: *B1, c2: {<<: *Base, angle: 5, jaw_l: 0.02}}',
    '{<<: *B1, c2: {<<: *Base, angle_deg: 5, jaw_l: 0.02}}',
])
def test_yaml_shared_beam_mappings(tmp_path, second_beam):
    file = tmp_path / 'collimators.yaml'
    file.write_text(f"""
    nemitt_x: 3.5e-6
    nemitt_y: 3.5e-6
    families:
      root: &Root {{angle: 10, jaw_R: -0.03}}
      base: &Base {{<<: *Root, Angle: 25, jaw_l: 0.04}}
    collimators:
      b1: &B1 {{c1: {{<<: *Base, length: 0.6}}}}
      b2: {second_beam}
    """)
    first = xc.CollimatorDatabase.from_yaml(file, beam=1)
    second = xc.CollimatorDatabase.from_yaml(file, beam=2)
    for db in (first, second):
        assert db['c1']['angle'] == 25
        assert db['c1']['jaw'] == [0.04, None]
        assert db['c1']['length'] == 0.6
    assert first.collimator_names == ['c1']
    if second_beam == '*B1':
        assert first.to_dict() == second.to_dict()
    else:
        assert second['c2']['angle'] == 5
        assert second['c2']['jaw'] == [0.02, None]


@pytest.mark.xcother
def test_yaml_single_uppercase_beam(tmp_path):
    file = tmp_path / 'collimators.yaml'
    file.write_text("""
    nemitt_x: 3.5e-6
    nemitt_y: 3.5e-6
    families:
      - &Base {angle: 15, gap: 5}
    collimators:
      B1:
        direct: {<<: *Base}
    """)
    db = xc.CollimatorDatabase.from_yaml(file)
    assert db['direct']['angle'] == 15
    with pytest.raises(ValueError, match='does not match'):
        xc.CollimatorDatabase.from_yaml(file, beam=2)


@pytest.mark.xcother
@pytest.mark.parametrize('section', ['families', 'collimators', None])
def test_yaml_merges_without_family_list(tmp_path, section):
    definitions = """\
root: &Root {angle: 10, jaw_l: 0.04}
base: &Base {<<: *Root, Angle: 15, jaw_L: 0.03}
child: {<<: *Base, angle: 0, jaw_l: 0.01}
"""
    direct = 'direct: {angle: 0, jaw_l: 0.01, <<: *Base}\n'
    if section == 'families':
        text = 'families:\n' + indent(definitions, '  ')
        text += 'collimators:\n  inherited: {family: child}\n  ' + direct
    elif section == 'collimators':
        text = 'collimators:\n' + indent(definitions + direct, '  ')
    else:
        text = definitions + direct
    file = tmp_path / 'collimators.yaml'
    file.write_text(text)
    db = xc.CollimatorDatabase.from_yaml(file, nemitt_x=3.5e-6, nemitt_y=3.5e-6)
    assert db['base']['angle'] == 15
    assert db['direct']['family'] is None
    for name in ('direct', 'child'):
        assert db[name]['angle'] == 0
        assert db[name]['jaw'] == [0.01, None]
    if section == 'families':
        assert db['inherited']['family'] == 'child'
        assert db['inherited']['angle'] == 0
        assert db['inherited']['jaw'] == [0.01, None]
    saved = db.to_dict()
    assert xc.CollimatorDatabase.from_dict(saved).to_dict() == saved


@pytest.mark.xcother
def test_per_jaw_yaml_open_gap(tmp_path):
    file = tmp_path / 'collimators.yaml'
    file.write_text("""
    nemitt_x: 3.5e-6
    nemitt_y: 3.5e-6
    families:
      - &F {gap_L: 5, gap_R: None}
    collimators:
      a: {<<: *F}
      b: {<<: *F, gap_L: none, gap_R: -4}
      c: {<<: *F, gap: [null, -4]}
      d: {<<: *F, gap: none}
    """)
    db = xc.CollimatorDatabase.from_yaml(file)
    assert db['a']['gap'] == db['f']['gap'] == [5, None]
    assert db['b']['gap'] == db['c']['gap'] == [None, -4]
    assert db['d']['gap'] is None
    saved = db.to_dict()
    assert saved['families']['f']['gap'] == [5, None]
    assert saved['collimators']['b']['gap'] == [None, -4]
    assert xc.CollimatorDatabase.from_dict(saved).to_dict() == saved


@pytest.mark.xcother
@pytest.mark.parametrize('settings', [
    {'jaw': 0.01, 'jaw_L': 0.02},
    {'gap': 5, 'gap_R': -6},
    {'gap': 5, 'angle_deg': 20, 'angle_R': 45},
    {'gap': 5, 'tilt_L_rad': 0.001, 'tilt_L_deg': 1},
])
def test_conflicting_per_jaw_settings(settings):
    with pytest.raises(ValueError, match='Use only one'):
        xc.CollimatorDatabase(collimator_dict={'c': settings}, nemitt_x=3e-6, nemitt_y=3e-6)


@pytest.mark.xcother
def test_loading():
    colldb_1 = xc.CollimatorDatabase.from_yaml(path / 'colldb_lhc_run3.yaml', beam=1, ignore_crystals=False)
    colldb_2 = xc.CollimatorDatabase.from_yaml(path / 'colldb_lhc_run3_b1.yaml', ignore_crystals=False)
    colldb_3 = xc.CollimatorDatabase.from_json(path / 'colldb_lhc_run3_b1.json', ignore_crystals=False)
    with open(path / 'colldb_lhc_run3_b1.json', 'r') as fid:
        colldb_4 = xc.CollimatorDatabase.from_dict(json.load(fid), ignore_crystals=False)
    df1 = colldb_1.to_pandas().reindex(sorted(colldb_1.to_pandas().columns), axis=1)
    df2 = colldb_2.to_pandas().reindex(sorted(colldb_2.to_pandas().columns), axis=1)
    df3 = colldb_3.to_pandas().reindex(sorted(colldb_3.to_pandas().columns), axis=1)
    df4 = colldb_4.to_pandas().reindex(sorted(colldb_4.to_pandas().columns), axis=1)
    assert df1.equals(df2)
    assert df2.equals(df3)
    assert df3.equals(df4)


@pytest.mark.xcother
def test_loading_no_families():
    colldb_1 = xc.CollimatorDatabase.from_yaml(path / 'colldb_lhc_run3.yaml', beam=1, ignore_crystals=False)
    colldb_2 = xc.CollimatorDatabase.from_yaml(path / 'colldb_lhc_run3_b1_no_families.yaml', nemitt_x=3.5e-6, nemitt_y=3.5e-6, ignore_crystals=False)
    df1 = colldb_1.to_pandas().reindex(sorted(colldb_1.to_pandas().columns), axis=1)
    df2 = colldb_2.to_pandas().reindex(sorted(colldb_2.to_pandas().columns), axis=1)
    df1_no_fam = df1.drop(['family', 'overwritten_keys'], axis=1)
    df2_no_fam = df2.drop(['family', 'overwritten_keys'], axis=1)
    assert df1_no_fam.equals(df2_no_fam)


@pytest.mark.xcother
def test_loading_no_merge():
    colldb_1 = xc.CollimatorDatabase.from_yaml(path / 'colldb_lhc_run3.yaml', beam=1, ignore_crystals=False)
    colldb_2 = xc.CollimatorDatabase.from_yaml(path / 'colldb_lhc_run3_b1_no_merge.yaml', ignore_crystals=False)
    df1 = colldb_1.to_pandas().reindex(sorted(colldb_1.to_pandas().columns), axis=1)
    df2 = colldb_2.to_pandas().reindex(sorted(colldb_2.to_pandas().columns), axis=1)
    assert df1.equals(df2)


@pytest.mark.xcother
def test_loading_crystals():
    colldb_1 = xc.CollimatorDatabase.from_yaml(path / 'colldb_lhc_run3.yaml', beam=1)
    colldb_2 = xc.CollimatorDatabase.from_yaml(path / 'colldb_lhc_run3.yaml', beam=1, ignore_crystals=False)
    df1 = colldb_1.to_pandas().reindex(sorted(colldb_1.to_pandas().columns), axis=1)
    df2 = colldb_2.to_pandas().reindex(sorted(colldb_2.to_pandas().columns), axis=1)
    df2_no_cry = df2.drop(['tcpch.a4l7.b1', 'tcpcv.a6l7.b1'], axis=0)
    assert df2_no_cry.equals(df1)


@pytest.mark.xcother
def test_loading_SixTrack():
    colldb_1 = xc.CollimatorDatabase.from_yaml(path / 'colldb_lhc_run3.yaml', beam=1)
    colldb_2 = xc.CollimatorDatabase.from_SixTrack(path / 'colldb_lhc_run3_b1.dat', nemitt_x=3.5e-6, nemitt_y=3.5e-6)
    df1 = colldb_1.to_pandas().reindex(sorted(colldb_1.to_pandas().columns), axis=1)
    df2 = colldb_2.to_pandas().reindex(sorted(colldb_2.to_pandas().columns), axis=1)
    # In SixTrack loader, families, and tilts are not loaded
    df1 = df1.drop(['overwritten_keys', 'tilt'], axis=1)
    df2 = df2.drop(['overwritten_keys', 'tilt'], axis=1)
    # In SixTrack loader, if a collimator has an individual gap setting, no family nor stage is assigned
    df2.loc['tcla.a6r7.b1', 'family'] = 'tcla7'
    df2.loc['tcla.a6r7.b1', 'stage'] = 'tertiary'
    # In SixTrack loader, non-active collimators default to active (but miss family keys etc)
    df2.loc[['tcsg.b4l7.b1', 'tcsg.e5r7.b1', 'tcsg.6r7.b1'], 'active'] = False
    df2.loc[['tcsg.b4l7.b1', 'tcsg.e5r7.b1', 'tcsg.6r7.b1'], 'family'] = 'tcsg7'
    df2.loc[['tcsg.b4l7.b1', 'tcsg.e5r7.b1', 'tcsg.6r7.b1'], 'gap'] = 6.5
    df2.loc[['tcsg.b4l7.b1', 'tcsg.e5r7.b1', 'tcsg.6r7.b1'], 'stage'] = 'secondary'
    # In SixTrack loader, information for parking is missing
    df2.loc[['tctph.4l1.b1', 'tctpv.4l1.b1', 'tctph.4l5.b1', 'tctpv.4l5.b1'], 'parking'] = 0.02
    df1 = df1.sort_index(axis=0)
    df2 = df2.sort_index(axis=0)
    assert df1.equals(df2)


@pytest.mark.xcother
def test_loading_SixTrack_crystals():
    colldb_1 = xc.CollimatorDatabase.from_yaml(path / 'colldb_lhc_run3.yaml', beam=1, ignore_crystals=False)
    colldb_2 = xc.CollimatorDatabase.from_SixTrack(path / 'colldb_lhc_run3_b1.dat', nemitt_x=3.5e-6, nemitt_y=3.5e-6, ignore_crystals=False)
    df1 = colldb_1.to_pandas().reindex(sorted(colldb_1.to_pandas().columns), axis=1)
    df2 = colldb_2.to_pandas().reindex(sorted(colldb_2.to_pandas().columns), axis=1)
    # In SixTrack loader, families, and tilts are not loaded
    df1 = df1.drop(['overwritten_keys', 'tilt'], axis=1)
    df2 = df2.drop(['overwritten_keys', 'tilt'], axis=1)
    # In SixTrack loader, if a collimator has an individual gap setting, no family nor stage is assigned
    df2.loc['tcla.a6r7.b1', 'family'] = 'tcla7'
    df2.loc['tcla.a6r7.b1', 'stage'] = 'tertiary'
    # In SixTrack loader, non-active collimators default to active (but miss family keys etc)
    df2.loc[['tcsg.b4l7.b1', 'tcsg.e5r7.b1', 'tcsg.6r7.b1'], 'active'] = False
    df2.loc[['tcsg.b4l7.b1', 'tcsg.e5r7.b1', 'tcsg.6r7.b1'], 'family'] = 'tcsg7'
    df2.loc[['tcsg.b4l7.b1', 'tcsg.e5r7.b1', 'tcsg.6r7.b1'], 'gap'] = 6.5
    df2.loc[['tcsg.b4l7.b1', 'tcsg.e5r7.b1', 'tcsg.6r7.b1'], 'stage'] = 'secondary'
    # In SixTrack loader, information for parking is missing
    df2.loc[['tctph.4l1.b1', 'tctpv.4l1.b1', 'tctph.4l5.b1', 'tctpv.4l5.b1'], 'parking'] = 0.02
    df1 = df1.sort_index(axis=0)
    df2 = df2.sort_index(axis=0)
    assert df1.equals(df2)


@pytest.mark.xcother
def test_dumping():
    colldb_1 = xc.CollimatorDatabase.from_yaml(path / 'colldb_lhc_run3.yaml', beam=1)
    colldb_2 = xc.CollimatorDatabase.from_yaml(path / 'colldb_lhc_run3.yaml', beam=2)
    colldb_1.to_yaml('out1')
    colldb_2.to_yaml('out2')
    colldb_3 = xc.CollimatorDatabase.from_yaml('out1.yaml', beam=1)
    colldb_4 = xc.CollimatorDatabase.from_yaml('out2.yaml', beam=2)
    df1 = colldb_1.to_pandas().reindex(sorted(colldb_1.to_pandas().columns), axis=1)
    df2 = colldb_2.to_pandas().reindex(sorted(colldb_2.to_pandas().columns), axis=1)
    df3 = colldb_3.to_pandas().reindex(sorted(colldb_3.to_pandas().columns), axis=1)
    df4 = colldb_4.to_pandas().reindex(sorted(colldb_4.to_pandas().columns), axis=1)
    assert df1.equals(df3)
    assert df2.equals(df4)
    (Path.cwd() / 'out1.yaml').unlink()
    (Path.cwd() / 'out2.yaml').unlink()
