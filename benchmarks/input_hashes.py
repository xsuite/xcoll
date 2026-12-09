"""Xcoll input fingerprints, independent of the loaders under benchmark."""

import hashlib
import json


def _sha256(data):
    return hashlib.sha256(data).hexdigest()


def _semantic_sha256(data):
    # Mapping order and whitespace are immaterial; sequence order is not.
    return _sha256(json.dumps(data, sort_keys=True, separators=(',', ':'),
                              ensure_ascii=True).encode('utf-8'))


def _canonical_colldb(data):
    """Translate only the known legacy normalised-emittance spelling.

    Do not use CollimatorDatabase.from_dict/to_dict here: a change in the
    implementation being measured must not redefine the benchmark workload.
    """
    data = dict(data)
    keys = {}
    for key in data:
        if isinstance(key, str) and key.lower() in ('emittance', 'nemitt_x', 'nemitt_y'):
            lower = key.lower()
            if lower in keys:
                raise ValueError(f'Duplicate emittance key: {key}')
            keys[lower] = key
    if 'emittance' in keys:
        if 'nemitt_x' in keys or 'nemitt_y' in keys:
            raise ValueError('Conflicting emittance representations')
        legacy = data.pop(keys['emittance'])
        planes = {k.lower(): v for k, v in legacy.items()}
        if len(legacy) != 2 or set(planes) != {'x', 'y'}:
            raise ValueError('Expected legacy x and y emittances')
        data.update(nemitt_x=planes['x'], nemitt_y=planes['y'])
    else:
        for key in ('nemitt_x', 'nemitt_y'):
            if key in keys:
                data[key] = data.pop(keys[key])
    return data


def input_hashes(sequence, database):
    """Capture raw and semantic hashes for the LHC JSON and YAML/JSON inputs.

    YAML merge keys are resolved by the safe YAML parser. JSON arrays and YAML
    lists retain their order. Neither parser invokes Xtrack or Xcoll code.
    Call outside the timed operation.
    """
    from ruamel.yaml import YAML

    seq = sequence.read_bytes()
    db = database.read_bytes()
    return {
        'sequence_sha256': _sha256(seq),
        'sequence_semantic_sha256': _semantic_sha256(json.loads(seq)),
        'collimator_database_sha256': _sha256(db),
        'collimator_database_semantic_sha256': _semantic_sha256(
            _canonical_colldb(YAML(typ='safe').load(db.decode('utf-8')))),
    }
