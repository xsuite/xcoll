import json
import warnings
from pathlib import Path

import pytest
import xcoll as xc


@pytest.mark.parametrize('cls', [xc.BlackAbsorber, xc.BlackCrystal])
@pytest.mark.parametrize('legacy,expected', [
    (3.5e-6, (3.5e-6, 3.5e-6)),
    ([3.25e-6], (3.25e-6, 3.25e-6)),
    ([3e-6, 3e-6], (3e-6, 3e-6)),
    ([2e-6, 2.5e-6], (2e-6, 2.5e-6)),
    ([None, 2e-6], (None, 2e-6)),
    (None, (None, None)),
])
def test_legacy_element_emittance(cls, legacy, expected):
    with pytest.warns(FutureWarning, match='emittance'):
        coll = cls(length=0.6, emittance=legacy)
    assert (coll.reference_optics.nemitt_x, coll.reference_optics.nemitt_y) == expected
    # Legacy element dictionaries should still load, but new dictionaries
    # must not contain the deprecated field.
    dct = coll.to_dict()
    assert 'emittance' not in dct
    assert (dct.get('nemitt_x'), dct.get('nemitt_y')) == expected
    legacy_dct = {k: v for k, v in dct.items() if k not in ('nemitt_x', 'nemitt_y')}
    legacy_dct['emittance'] = legacy
    with pytest.warns(FutureWarning, match='emittance'):
        restored = cls.from_dict(legacy_dct)
    assert (restored.reference_optics.nemitt_x, restored.reference_optics.nemitt_y) == expected
    with pytest.warns(FutureWarning, match='emittance'):
        restored.emittance = legacy
    assert (restored.reference_optics.nemitt_x, restored.reference_optics.nemitt_y) == expected
    with pytest.warns(FutureWarning, match='emittance'):
        value = restored.emittance
    if None in expected:
        assert value is None
    elif expected[0] == expected[1]:
        assert value == expected[0]
    else:
        assert value == list(expected)
    with warnings.catch_warnings():
        warnings.simplefilter('error', FutureWarning)
        modern = cls(length=0.6, nemitt_x=expected[0], nemitt_y=expected[1])
        modern = cls.from_dict(modern.to_dict())
    assert (modern.reference_optics.nemitt_x, modern.reference_optics.nemitt_y) == expected


@pytest.mark.parametrize('cls', [xc.BlackAbsorber, xc.BlackCrystal])
def test_conflicting_element_emittance(cls):
    with pytest.warns(FutureWarning, match='emittance'):
        with pytest.raises(ValueError, match='Cannot provide both'):
            cls(length=0.6, emittance=2e-6, nemitt_x=2e-6)


@pytest.fixture
def database_data():
    return json.loads((Path(__file__).parent / 'data/colldb_lhc_run3_b1.json').read_text())


def test_legacy_database_emittance(database_data, tmp_path):
    from ruamel.yaml import YAML

    legacy = dict(database_data)
    ex, ey = legacy.pop('nemitt_x'), legacy.pop('nemitt_y')
    legacy['emittance'] = {'x': ex, 'y': ey}
    with pytest.warns(FutureWarning, match='emittance'):
        db = xc.CollimatorDatabase.from_dict(legacy)
    assert legacy['emittance'] == {'x': ex, 'y': ey}
    assert (db.nemitt_x, db.nemitt_y) == (ex, ey)
    with pytest.warns(FutureWarning, match='emittance'):
        with pytest.raises(ValueError, match='Cannot provide both'):
            xc.CollimatorDatabase.from_dict(dict(legacy, nemitt_x=ex, nemitt_y=ey))
    for suffix, loader, writer in [
        ('json', xc.CollimatorDatabase.from_json, lambda d, f: json.dump(d, f)),
        ('yaml', xc.CollimatorDatabase.from_yaml, lambda d, f: YAML(typ='safe').dump(d, f)),
    ]:
        path = tmp_path / f'legacy.{suffix}'
        with path.open('w') as stream:
            writer(legacy, stream)
        with pytest.warns(FutureWarning, match='emittance'):
            restored = loader(path, nemitt_x=ex, nemitt_y=ey)
        assert (restored.nemitt_x, restored.nemitt_y) == (ex, ey)
        modern = restored.to_dict()
        assert 'emittance' not in modern
        assert (modern['nemitt_x'], modern['nemitt_y']) == (ex, ey)
        with path.open('w') as stream:
            writer(modern, stream)
        with warnings.catch_warnings():
            warnings.simplefilter('error', FutureWarning)
            restored = loader(path)
        assert (restored.nemitt_x, restored.nemitt_y) == (ex, ey)
