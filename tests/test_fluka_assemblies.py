# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2025.                 #
# ######################################### #

import json
from math import pi

import pytest

import xcoll as xc
from xcoll.scattering_routines.fluka import environment
from xcoll.scattering_routines.fluka.environment import FlukaInterface
from xcoll.xaux import FsPath


@pytest.mark.serial
@pytest.mark.fluka
def test_registry_initialisation():
    xc.fluka.interface # Force initialization
    assert xc.FlukaPrototype._registry is xc.FlukaAssembly._registry
    assert len(xc.FlukaPrototype._registry) >= 7 # Has at least Maria crystals and Donadon test assembly
    assert len([pro for pro in xc.FlukaPrototype._registry if isinstance(pro, xc.FlukaAssembly)]) >= 1
    assert len([pro for pro in xc.FlukaPrototype._registry if not isinstance(pro, xc.FlukaAssembly)]) >= 6


@pytest.mark.serial
@pytest.mark.fluka
def test_new_null():
    xc.fluka.interface # Force initialization
    new_pro = xc.FlukaPrototype()
    assert new_pro._is_null
    assert new_pro not in xc.FlukaPrototype._registry
    new_pro = xc.FlukaAssembly()
    assert new_pro._is_null
    assert new_pro not in xc.FlukaPrototype._registry


@pytest.mark.serial
@pytest.mark.fluka
def test_new_prototype():
    xc.fluka.interface # Force initialization
    prototypes_before = xc.FlukaPrototype._registry.copy()
    with pytest.raises(ValueError, match="Both 'fedb_series' and 'fedb_tag' must be provided."):
        new_pro = xc.FlukaPrototype(fedb_series='test')
    with pytest.raises(ValueError, match="Both 'fedb_series' and 'fedb_tag' must be provided."):
        new_pro = xc.FlukaPrototype(fedb_tag='proto')
    new_pro = xc.FlukaPrototype(fedb_series='test', fedb_tag='proto')
    assert not new_pro._is_null
    assert new_pro in xc.FlukaPrototype._registry
    assert xc.FlukaPrototype._registry == prototypes_before + [new_pro]

    prototypes_before = xc.FlukaPrototype._registry.copy()
    new_pro_copy = xc.FlukaPrototype(fedb_series='test', fedb_tag='proto')
    assert new_pro_copy is new_pro
    assert xc.FlukaPrototype._registry == prototypes_before
    assert new_pro.name == 'proto'
    assert str(new_pro) == "FlukaPrototype 'proto': tag proto in test series"
    assert new_pro.file is not None
    assert new_pro.file.as_posix() == (xc.interface.data_dir / 'fedb' / 'prototypes' / 'test_proto.inp').as_posix()
    assert not new_pro.exists()

    assert new_pro.to_dict() == {'__class__': 'FlukaPrototype',
                                 'name': 'proto',
                                 'fedb_series': 'test',
                                 'fedb_tag': 'proto',
                                 'angle_deg': 0,
                                 'is_crystal': False,
                                 'allow_prefiltering': False,
                                 'is_broken': False}
    with pytest.raises(ValueError, match="Prototype 'proto' does not exist in the FEDB!"):
        coll = xc.FlukaCollimator(assembly=new_pro)
    new_pro.delete()


@pytest.mark.serial
@pytest.mark.fluka
def test_prototype_with_files():
    new_pro1 = xc.FlukaPrototype(fedb_series='test', fedb_tag='proto1')
    new_pro2 = xc.FlukaPrototype(fedb_series='test', fedb_tag='proto2')
    with open("pro_body.txt", "w") as f:
        f.write("RPP PRO_BODY   0.0 9.0 -4.42 4.42 -60. 60.\n")
        f.write("PRO_Jawl    25 | +PRO_BODY\n")
        f.write("ASSIGNMA    AC150GPH  PRO_Jawl\n")
    new_pro1.file = "pro_body.txt"
    new_pro2.file = "pro_body.txt"
    FsPath("pro_body.txt").unlink()
    assert new_pro1.file.exists()
    assert new_pro1.exists()
    assert new_pro2.file.exists()
    assert new_pro2.exists()
    assert str(new_pro1) == "FlukaPrototype 'proto1': tag proto1 in test series"
    assert str(new_pro2) == "FlukaPrototype 'proto2': tag proto2 in test series"

    coll1 = xc.FlukaCollimator(assembly=new_pro1)
    assert coll1.assembly is new_pro1
    assert new_pro1 in xc.FlukaPrototype._registry
    assert new_pro2 in xc.FlukaPrototype._registry

    coll2 = xc.FlukaCollimator(assembly=new_pro1)
    assert coll1.assembly is new_pro1
    assert coll2.assembly is new_pro1
    assert new_pro1 in xc.FlukaPrototype._registry
    assert new_pro2 in xc.FlukaPrototype._registry

    coll3 = xc.FlukaCollimator(assembly=new_pro2)
    coll3.jaw = 1.2e-3
    assert coll1.assembly is new_pro1
    assert coll2.assembly is new_pro1
    assert coll3.assembly is new_pro2
    assert new_pro1 in xc.FlukaPrototype._registry
    assert new_pro2 in xc.FlukaPrototype._registry

    coll1.assembly = new_pro2
    assert coll1.assembly is new_pro2
    assert coll2.assembly is new_pro1
    assert coll3.assembly is new_pro2
    assert new_pro1 in xc.FlukaPrototype._registry
    assert new_pro2 in xc.FlukaPrototype._registry

    new_pro1.delete()
    assert coll1.assembly is new_pro2
    assert coll2.assembly is None
    assert coll3.assembly is new_pro2
    assert not new_pro1.file.exists()
    assert not new_pro1.exists()
    assert new_pro2.file.exists()
    assert new_pro2.exists()
    assert new_pro1 not in xc.FlukaPrototype._registry
    assert new_pro2 in xc.FlukaPrototype._registry
    assert str(new_pro1) == "FlukaPrototype 'proto1': tag proto1 in test series <defunct>"
    assert str(new_pro2) == "FlukaPrototype 'proto2': tag proto2 in test series"

    new_pro2.delete()
    assert coll1.assembly is None
    assert coll2.assembly is None
    assert coll3.assembly is None
    assert not new_pro1.file.exists()
    assert not new_pro1.exists()
    assert not new_pro2.file.exists()
    assert not new_pro2.exists()
    assert new_pro1 not in xc.FlukaPrototype._registry
    assert new_pro2 not in xc.FlukaPrototype._registry
    assert str(new_pro1) == "FlukaPrototype 'proto1': tag proto1 in test series <defunct>"
    assert str(new_pro2) == "FlukaPrototype 'proto2': tag proto2 in test series <defunct>"


@pytest.mark.serial
@pytest.mark.fluka
def test_new_assembly():
    xc.fluka.interface # Force initialization
    assemblies_before = xc.FlukaAssembly._registry.copy()
    with pytest.raises(ValueError, match="Both 'fedb_series' and 'fedb_tag' must be provided."):
        new_assm = xc.FlukaAssembly(fedb_series='test')
    with pytest.raises(ValueError, match="Both 'fedb_series' and 'fedb_tag' must be provided."):
        new_assm = xc.FlukaAssembly(fedb_tag='assm')
    new_assm = xc.FlukaAssembly(fedb_series='test', fedb_tag='assm')
    assert not new_assm._is_null
    assert new_assm in xc.FlukaPrototype._registry
    assert xc.FlukaPrototype._registry == assemblies_before + [new_assm]
    assemblies_before = xc.FlukaAssembly._registry.copy()
    new_assm_copy = xc.FlukaAssembly(fedb_series='test', fedb_tag='assm')
    assert new_assm_copy is new_assm
    assert xc.FlukaPrototype._registry == assemblies_before
    assert new_assm.name == 'assm'
    assert str(new_assm) == "FlukaAssembly 'assm': tag assm in test series"
    assert hasattr(new_assm, 'file')
    assert new_assm.file is not None
    assert new_assm.files is None
    assert new_assm.file.as_posix() == (xc.interface.data_dir / 'fedb' / 'assemblies' / 'test_assm.lbp').as_posix()
    assert not new_assm.exists()
    assert new_assm.to_dict() == {'__class__': 'FlukaAssembly',
                                 'name': 'assm',
                                 'fedb_series': 'test',
                                 'fedb_tag': 'assm',
                                 'angle_deg': 0,
                                 'is_crystal': False,
                                 'allow_prefiltering': False,
                                 'is_broken': False}
    with pytest.raises(ValueError, match="Assembly 'assm' does not exist in the FEDB!"):
        coll = xc.FlukaCollimator(assembly=new_assm)
    new_assm.delete(_ignore_files=True)


@pytest.mark.serial
@pytest.mark.fluka
def test_assembly_with_files():
    xc.fluka.interface # Force initialization
    # Create prototypes needed for the assembly
    new_pro_jaw = xc.FlukaPrototype(fedb_series='test', fedb_tag='PROTO_B')
    with open("pro_body.txt", "w") as f:
        f.write("RPP PROTO_B   0.0 9.0 -4.42 4.42 -60. 60.\n")
        f.write("PROTO_B    5 +PROTO_B\n")
        f.write("ASSIGNMA    AC150GPH  PROTO_B\n")
    new_pro_jaw.file = "pro_body.txt"
    FsPath("pro_body.txt").unlink()
    new_pro_tank = xc.FlukaPrototype(fedb_series='test', fedb_tag='PROTO_T')
    with open("pro_body.txt", "w") as f:
        f.write("RPP PROTO_T  -28 28 -28 28 -65 65\n")
        f.write("RPP PROTO_I  -28 28 -28 28 -65 65\n")
        f.write("PROTO_T     5 +PROTO_T -PROTO_I\n")
        f.write("PROTO_I     5 +PROTO_I\n")
        f.write("ASSIGNMA    VACUUM  PROTO_T\n")
        f.write("ASSIGNMA    VACUUM  PROTO_I\n")
    new_pro_tank.file = "pro_body.txt"
    FsPath("pro_body.txt").unlink()

    # Create assemblies
    new_assm1 = xc.FlukaAssembly(fedb_series='test', fedb_tag='ASSM1')
    with open("assembly.txt", "w") as f:
        f.write("PROTOTYPE       PROTO_T\n")
        f.write("FEDB_TAG        PROTO_T\n")
        f.write("FEDB_SERIES     test\n")
        f.write("ROT-DEFI         0.0       0.0       0.0     100.0   -3000.0    1000.0 proto\n")
        f.write("PROTOTYPE       PROTO_B\n")
        f.write("FEDB_TAG        PROTO_B\n")
        f.write("FEDB_SERIES     test\n")
        f.write("ROT-DEFI         0.0       0.0       0.0       0.0   -3000.0    1000.0 proto\n")
        f.write("ASSEMBLY        ASSM1\n")
        f.write("BODY        CONTAINO    CONTAINO    PROTO_T     test     PROTO_T    1\n")
        f.write("BODY        CONTAINI    CONTAINO    PROTO_I     test     PROTO_T    1\n")
        f.write("BODY        JAW_POS     JAW_POS     PROTO_B     test     PROTO_B    1\n")
        f.write("BODY        JAW_NEG     JAW_NEG     PROTO_B     test     PROTO_B    1\n")
        f.write("REGION      *           EXTERNAL    *           -CONTAINO\n")
        f.write("REGION      TANK        LATTICE     CONTAINO    +CONTAINO -CONTAINI\n")
        f.write("REGION      INNERVAC    VACUUM      *           +CONTAINI -JAW_POS -JAW_NEG\n")
        f.write("REGION      JAW_POS     LATTICE     JAW_POS     +JAW_POS\n")
        f.write("REGION      JAW_NEG     LATTICE     JAW_NEG     +JAW_NEG\n")
        f.write("ROT-DEFI             0.0         0.0         0.0         0.0         0.0         0.0 CONTAINO\n")
        f.write("ROT-DEFI             0.0         0.0         0.0         0.0         0.0         0.0 JAW_POS\n")
        f.write("ROT-DEFI           300.0         0.0       180.0         0.0         0.0         0.0 JAW_NEG\n")
    new_assm1.file = "assembly.txt"
    FsPath("assembly.txt").unlink()
    new_assm2 = xc.FlukaAssembly(fedb_series='test', fedb_tag='ASSM2')
    with open("assembly.txt", "w") as f:
        f.write("PROTOTYPE       PROTO_T\n")
        f.write("FEDB_TAG        PROTO_T\n")
        f.write("FEDB_SERIES     test\n")
        f.write("ROT-DEFI         0.0       0.0       0.0     100.0   -3000.0    1000.0 proto\n")
        f.write("PROTOTYPE       PROTO_B\n")
        f.write("FEDB_TAG        PROTO_B\n")
        f.write("FEDB_SERIES     test\n")
        f.write("ROT-DEFI         0.0       0.0       0.0       0.0   -3000.0    1000.0 proto\n")
        f.write("ASSEMBLY        ASSM2\n")
        f.write("BODY        CONTAINO    CONTAINO    PROTO_T     test     PROTO_T    1\n")
        f.write("BODY        CONTAINI    CONTAINO    PROTO_I     test     PROTO_T    1\n")
        f.write("BODY        JAW_POS     JAW_POS     PROTO_B     test     PROTO_B    1\n")
        f.write("BODY        JAW_NEG     JAW_NEG     PROTO_B     test     PROTO_B    1\n")
        f.write("REGION      *           EXTERNAL    *           -CONTAINO\n")
        f.write("REGION      TANK        LATTICE     CONTAINO    +CONTAINO -CONTAINI\n")
        f.write("REGION      INNERVAC    VACUUM      *           +CONTAINI -JAW_POS -JAW_NEG\n")
        f.write("REGION      JAW_POS     LATTICE     JAW_POS     +JAW_POS\n")
        f.write("REGION      JAW_NEG     LATTICE     JAW_NEG     +JAW_NEG\n")
        f.write("ROT-DEFI             0.0         0.0         0.0         0.0         0.0         0.0 CONTAINO\n")
        f.write("ROT-DEFI             0.0         0.0         0.0         0.0         0.0         0.0 JAW_POS\n")
        f.write("ROT-DEFI           300.0         0.0       180.0         0.0         0.0         0.0 JAW_NEG\n")
    new_assm2.file = "assembly.txt"
    FsPath("assembly.txt").unlink()

    assert new_assm1.file.exists()
    assert new_assm2.file.exists()
    assert new_assm1.exists()
    assert new_assm2.exists()
    assert new_assm1.prototypes == [new_pro_tank, new_pro_jaw]
    assert new_assm2.prototypes == [new_pro_tank, new_pro_jaw]
    files  = {new_pro_jaw.file.as_posix(), new_pro_tank.file.as_posix()}
    files |= set([new_assm1.file.as_posix()])
    assert set([ff.as_posix() for ff in new_assm1.files]) == files
    files  = {new_pro_jaw.file.as_posix(), new_pro_tank.file.as_posix()}
    files |= set([new_assm2.file.as_posix()])
    assert set([ff.as_posix() for ff in new_assm2.files]) == files
    assert new_assm1.check_file_valid()
    assert new_assm2.check_file_valid()
    assert str(new_assm1) == "FlukaAssembly 'ASSM1': tag ASSM1 in test series"
    assert str(new_assm2) == "FlukaAssembly 'ASSM2': tag ASSM2 in test series"

    coll1 = xc.FlukaCollimator(assembly=new_assm1)
    assert coll1.assembly is new_assm1
    assert new_assm1 in xc.FlukaPrototype._registry
    assert new_assm2 in xc.FlukaPrototype._registry

    coll2 = xc.FlukaCollimator(assembly=new_assm1)
    assert coll1.assembly is new_assm1
    assert coll2.assembly is new_assm1
    assert new_assm1 in xc.FlukaPrototype._registry
    assert new_assm2 in xc.FlukaPrototype._registry

    coll3 = xc.FlukaCollimator(assembly=new_assm2)
    coll3.jaw = 1.2e-3
    assert coll1.assembly is new_assm1
    assert coll2.assembly is new_assm1
    assert coll3.assembly is new_assm2
    assert new_assm1 in xc.FlukaPrototype._registry
    assert new_assm2 in xc.FlukaPrototype._registry

    coll1.assembly = new_assm2
    assert coll1.assembly is new_assm2
    assert coll2.assembly is new_assm1
    assert coll3.assembly is new_assm2
    assert new_assm1 in xc.FlukaPrototype._registry
    assert new_assm2 in xc.FlukaPrototype._registry

    new_assm1.delete()
    assert coll1.assembly is new_assm2
    assert coll2.assembly is None
    assert coll3.assembly is new_assm2
    assert not new_assm1.file.exists()
    assert new_assm1.files is None
    assert not new_assm1.exists()
    assert new_assm2.file.exists()
    assert all(ff.exists() for ff in new_assm2.files)
    assert new_assm2.exists()
    assert new_pro_jaw.file.exists()
    assert new_pro_jaw.exists()
    assert new_pro_tank.file.exists()
    assert new_pro_tank.exists()
    assert new_pro_jaw in xc.FlukaPrototype._registry
    assert new_pro_tank in xc.FlukaPrototype._registry
    assert new_assm1 not in xc.FlukaPrototype._registry
    assert new_assm2 in xc.FlukaPrototype._registry
    assert str(new_assm1) == "FlukaAssembly 'ASSM1': tag ASSM1 in test series <defunct>"
    assert str(new_assm2) == "FlukaAssembly 'ASSM2': tag ASSM2 in test series"

    new_assm2.delete()
    assert coll1.assembly is None
    assert coll2.assembly is None
    assert coll3.assembly is None
    assert not new_assm1.file.exists()
    assert new_assm1.files is None
    assert not new_assm1.exists()
    assert not new_assm2.file.exists()
    assert new_assm2.files is None
    assert not new_assm2.exists()
    assert not new_pro_jaw.file.exists()
    assert not new_pro_jaw.exists()
    assert not new_pro_tank.file.exists()
    assert not new_pro_tank.exists()
    assert new_pro_jaw not in xc.FlukaPrototype._registry
    assert new_pro_tank not in xc.FlukaPrototype._registry
    assert new_assm1 not in xc.FlukaPrototype._registry
    assert new_assm2 not in xc.FlukaPrototype._registry
    assert str(new_assm1) == "FlukaAssembly 'ASSM1': tag ASSM1 in test series <defunct>"
    assert str(new_assm2) == "FlukaAssembly 'ASSM2': tag ASSM2 in test series <defunct>"


@pytest.mark.serial
@pytest.mark.fluka
def test_generic_no_zero_size():
    xc.fluka.interface # Force initialization
    # A CollimatorDatabase passes a width and height of zero when they are not defined
    coll = xc.FlukaCollimator(length=0.6, material=xc.materials.MolybdenumGraphite, width=0, height=0)
    assert coll.assembly.fedb_series == 'generic'
    assert coll.assembly.width == 0.25
    assert coll.assembly.height == 0.25
    crystal = xc.FlukaCrystal(length=0.004, material=xc.materials.Silicon, bending_radius=80, side='+', width=0, height=0)
    assert crystal.assembly.fedb_series == 'generic'
    assert crystal.assembly.width == 0.02
    assert crystal.assembly.height == 0.05


@pytest.mark.serial
@pytest.mark.fluka
def test_generic_tank_size():
    from xcoll.scattering_routines.fluka.generic_prototype import _body
    # The LineBuilder removes a collimator when its opening + jaw width reach the tank
    body, tank = _body('GEN', 0.6, 0.25, 0.25)
    assert 'RPP GEN_B   0.0 25.0 -12.5 12.5' in body
    assert 'RPP GEN_T  -50 50 -50 50' in tank
    assert 'RPP GEN_I  -50 50 -50 50' in tank

@pytest.mark.xcother
@pytest.mark.parametrize('cls', [xc.FlukaPrototype, xc.FlukaAssembly])
def test_fluka_explicit_angle_units(cls, monkeypatch):
    monkeypatch.setattr(xc.FlukaPrototype, '_registry', [])
    rad = cls(fedb_series='test', fedb_tag='rad', angle_rad=pi/2)
    deg = cls(fedb_series='test', fedb_tag='deg', angle_deg=90)
    assert rad.angle_rad == pytest.approx(pi/2)
    assert deg.angle_rad == pytest.approx(pi/2)
    assert rad.angle_deg == pytest.approx(90)
    assert deg.angle_deg == pytest.approx(90)
    assert xc.FlukaPrototype().angle_rad is None
    assert xc.FlukaAssembly().angle_deg is None
    dct = rad.to_dict()
    assert dct['angle_deg'] == pytest.approx(90)
    assert 'angle' not in dct and 'angle_rad' not in dct
    assert cls.from_dict(dct).angle_rad == pytest.approx(pi/2)
    assert cls.from_dict({**dct, 'angle_deg': 45}).angle_rad == pytest.approx(pi/4)
    rad_dct = {key: val for key, val in dct.items() if key != 'angle_deg'}
    assert cls.from_dict({**rad_dct, 'angle_rad': pi/2}).angle_deg == pytest.approx(90)
    with pytest.raises(ValueError, match='Obsolete FLUKA'):
        cls.from_dict({**rad_dct, 'angle': pi/2})
    with pytest.raises(ValueError, match='Use only one'):
        cls.from_dict({**dct, 'angle_rad': pi/2})
    with pytest.warns(FutureWarning, match='angle_rad'):
        old = cls(fedb_series='test', fedb_tag='old', angle=pi/2)
    with pytest.warns(FutureWarning, match='angle_rad'):
        assert old.angle == pytest.approx(pi/2)
    assert old.angle_deg == pytest.approx(90)


@pytest.fixture
def fedb_interface(tmp_path, monkeypatch):
    class MockInterface:
        fedb = FsPath(tmp_path / 'fedb')
        _fedb_readonly = False
        _fedb_lock = environment.FileLock(fedb / '.xcoll.lock')
        _locked_fedb = FlukaInterface._locked_fedb
        _install_fedb = FlukaInterface._install_fedb
        _load_fedb_registry = FlukaInterface._load_fedb_registry
        _import_fedb = FlukaInterface._import_fedb
        _find_obsolete_fedb_metadata = FlukaInterface._find_obsolete_fedb_metadata
        _assert_fedb_metadata_current = FlukaInterface._assert_fedb_metadata_current
        _init_fedb = FlukaInterface._init_fedb
        import_fedb = FlukaInterface.import_fedb

    interface = MockInterface()
    template = FsPath(tmp_path / 'template')
    for directory in ('assemblies', 'materials', 'stepsizes', 'metadata/coupling', 'prototypes'):
        (template / directory).mkdir(parents=True)
    (template / 'materials' / 'materials.inp').write_text('bundled materials')
    monkeypatch.setattr(environment, '_FEDB_TEMPLATE', template)
    monkeypatch.setattr(xc.FlukaPrototype, '_registry', [])
    monkeypatch.setattr(xc.fluka, '_interface', interface)
    monkeypatch.setattr(xc.fluka, '_engine', None)
    return interface, template


def _write_metadata(directory, filename, *, series, tag, cls='FlukaAssembly', **angle):
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / filename
    path.write_text(json.dumps({'__class__': cls, 'fedb_series': series,
                               'fedb_tag': tag, **angle}))
    return path


@pytest.mark.xcother
def test_bundled_fedb_metadata_updates_automatically(fedb_interface):
    interface, template = fedb_interface
    filename = 'test_bundled.lbp.json'
    current = _write_metadata(template / 'metadata', filename,
                              series='test', tag='bundled', angle_deg=90)
    installed = _write_metadata(interface.fedb / 'metadata', filename,
                                series='test', tag='bundled', angle=pi/2)
    interface._init_fedb()
    assert installed.read_bytes() == current.read_bytes()
    assert not interface._obsolete_fedb_metadata
    assert xc.fluka.assemblies['test_bundled'].angle_rad == pytest.approx(pi/2)
    # Initialising again is harmless.
    interface._init_fedb()
    assert installed.read_bytes() == current.read_bytes()


@pytest.mark.xcother
def test_obsolete_fedb_metadata_requires_reimport(fedb_interface, tmp_path):
    interface, template = fedb_interface
    source = FsPath(tmp_path / 'external')
    for directory in ('assemblies', 'prototypes', 'materials'):
        (source / directory).mkdir(parents=True)
        (interface.fedb / directory).mkdir(parents=True)
    (source / 'materials' / 'materials.inp').write_text('external materials')
    for directory, filename, cls, tag in (
            ('assemblies', 'test_assembly.lbp', 'FlukaAssembly', 'assembly'),
            ('prototypes', 'test_prototype.inp', 'FlukaPrototype', 'prototype')):
        (source / directory / filename).write_text('new geometry')
        (interface.fedb / directory / filename).write_text('old geometry')
        _write_metadata(template / 'metadata' / 'coupling', filename + '.json',
                        series='test', tag=tag, cls=cls, angle_deg=90)
        _write_metadata(interface.fedb / 'metadata', filename + '.json',
                        series='test', tag=tag, cls=cls, angle=pi/2)
    interface._init_fedb()
    assert xc.fluka.interface is interface  # Recovery must remain accessible.
    assert not xc.FlukaPrototype._registry
    for attr in ('assemblies', 'prototypes', 'engine'):
        with pytest.raises(RuntimeError, match='reimport the original FEDB') as exc:
            getattr(xc.fluka, attr)
        assert str(interface.fedb) in str(exc.value)
        assert 'test_assembly.lbp.json' in str(exc.value)
    # Reimport replaces obsolete entries even with the default overwrite=False.
    interface.import_fedb(source)
    assert not interface._obsolete_fedb_metadata
    assert xc.fluka.assemblies['test_assembly'].angle_deg == pytest.approx(90)
    assert xc.fluka.prototypes['test_prototype'].angle_deg == pytest.approx(90)
    assert (interface.fedb / 'assemblies' / 'test_assembly.lbp').read_text() == 'new geometry'


@pytest.mark.xcother
def test_custom_obsolete_fedb_metadata_is_preserved(fedb_interface, tmp_path):
    interface, template = fedb_interface
    path = _write_metadata(interface.fedb / 'metadata', 'custom_assembly.lbp.json',
                           series='custom', tag='assembly', angle=pi/2)
    old = path.read_bytes()
    interface._init_fedb()
    assert interface._obsolete_fedb_metadata == {path.name}
    assert path.read_bytes() == old
    source = FsPath(tmp_path / 'external')
    (source / 'assemblies').mkdir(parents=True)
    (source / 'materials').mkdir()
    (source / 'assemblies' / 'custom_assembly.lbp').write_text('external geometry')
    (source / 'materials' / 'materials.inp').write_text('external materials')
    with pytest.raises(RuntimeError, match='custom_assembly.lbp.json'):
        interface.import_fedb(source, overwrite=True)
    assert path.read_bytes() == old
    # An explicit correction by the owner restores access.
    _write_metadata(path.parent, path.name, series='custom', tag='assembly', angle_deg=90)
    interface._init_fedb()
    assert not interface._obsolete_fedb_metadata
    assert xc.fluka.assemblies['custom_assembly'].angle_deg == pytest.approx(90)
