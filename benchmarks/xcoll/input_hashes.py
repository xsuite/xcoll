"""Xcoll input fingerprints, independent of the loaders under benchmark."""

import gzip
import hashlib
import json
import re

# The previous, unversioned fingerprints discarded YAML family anchors and
# mapping order. They must not be compared to this version.
SEMANTIC_HASH_VERSION = 1


def _sha256(data):
    return hashlib.sha256(data).hexdigest()


def _semantic_sha256(data):
    return _sha256(json.dumps(data, separators=(',', ':'),
                              ensure_ascii=True).encode('utf-8'))


def _unique_mapping(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError('Duplicate JSON mapping key')
    return result


def _canonical_colldb(data):
    """Preserve YAML anchors, merge keys, tags and mapping/sequence order.

    Xcoll uses family anchor names and explicit overrides. A safe-load/dump
    round trip loses that information. Only normalise the known top-level
    emittance spelling, without invoking the loader under test.
    """
    from ruamel.yaml import YAML
    from ruamel.yaml.nodes import MappingNode, ScalarNode, SequenceNode

    yaml = YAML(typ='rt')
    root = yaml.compose(data.decode('utf-8'))
    if not isinstance(root, MappingNode):
        raise ValueError('Expected a collimator database mapping')

    seen = set()

    def encode(node):
        if id(node) in seen:
            return ['alias', node.anchor]
        seen.add(id(node))
        if isinstance(node, MappingNode):
            value = [[encode(k), encode(v)] for k, v in node.value]
        elif isinstance(node, SequenceNode):
            value = [encode(v) for v in node.value]
        else:
            value = node.value
        return [node.tag, node.anchor, value]

    def plain_key(node):
        if isinstance(node, ScalarNode) and node.tag == 'tag:yaml.org,2002:str' and not node.anchor:
            return node.value.lower()
        return None

    def emittance_value(node):
        if (not isinstance(node, ScalarNode) or node.anchor
                or node.tag not in ('tag:yaml.org,2002:float', 'tag:yaml.org,2002:int')):
            raise ValueError('Expected an unanchored numeric emittance')
        # Keep numeric spellings conservative except for ordinary decimal
        # emittances (e.g. 3.5e-6 and 3.5e-06). The node tag is retained.
        value = node.value
        if (node.tag == 'tag:yaml.org,2002:float'
                and re.fullmatch(r'[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?', value)):
            value = float(value)
        return [node.tag, value]

    # Normalise only simple literal emittance fields. Do not resolve merges,
    # reorder other keys, or discard arbitrary YAML anchors or aliases.
    if any(key.tag == 'tag:yaml.org,2002:merge' for key, _ in root.value):
        # Top-level merges may themselves supply emittances. Retain the
        # complete node graph instead of guessing override precedence.
        return [yaml.version or (1, 2), encode(root)]
    entries, emittances = [], {}
    for key, value in root.value:
        name = plain_key(key)
        if name not in ('emittance', 'nemitt_x', 'nemitt_y'):
            entries.append([encode(key), encode(value)])
            continue
        if name in emittances:
            raise ValueError(f'Duplicate emittance key: {name}')
        if name == 'emittance':
            if not isinstance(value, MappingNode) or value.anchor:
                raise ValueError('Expected an unanchored legacy emittance mapping')
            planes = {plain_key(k): emittance_value(v) for k, v in value.value}
            if len(value.value) != 2 or set(planes) != {'x', 'y'}:
                raise ValueError('Expected legacy x and y emittances')
            emittances[name] = planes
        else:
            emittances[name] = emittance_value(value)
    if 'emittance' in emittances:
        if len(emittances) != 1:
            raise ValueError('Conflicting emittance representations')
        legacy = emittances['emittance']
        emittances = {f'nemitt_{plane}': value for plane, value in legacy.items()}
    return [yaml.version or (1, 2), root.tag, root.anchor, entries,
            sorted(emittances.items())]


def file_fingerprint(data, *, kind):
    """Return (raw, semantic) SHA-256 digests of the same input bytes."""
    if kind == 'sequence':
        canonical = json.loads(data, object_pairs_hook=_unique_mapping)
    elif kind == 'collimator_database':
        canonical = _canonical_colldb(data)
    else:
        raise ValueError(f'Unknown input kind: {kind}')
    return _sha256(data), _semantic_sha256(canonical)


def input_hashes(sequence, database):
    """Flat fingerprints for performance benchmark workload metadata."""
    result = {'semantic_hash_version': SEMANTIC_HASH_VERSION}
    for name, path in (('sequence', sequence), ('collimator_database', database)):
        # Hash the original JSON payload, not its gzip transport.
        # This preserves historical raw and semantic fingerprints.
        data = path.read_bytes()
        if name == "sequence" and path.suffix == ".gz":
            data = gzip.decompress(data)
        raw, semantic = file_fingerprint(data, kind=name)
        result[f'{name}_sha256'] = raw
        result[f'{name}_semantic_sha256'] = semantic
    return result


def lhc_input_hashes(sequence, database):
    """Named file fingerprints for the Everest physics reference metadata."""
    flat = input_hashes(sequence, database)
    # Keep the logical sequence filename stable across compression.
    files = (('sequence', sequence.name.removesuffix('.gz')),
             ('collimator_database', database.name))
    return dict(hashes={name: flat[f'{kind}_sha256'] for kind, name in files},
                semantic_hashes={name: flat[f'{kind}_semantic_sha256'] for kind, name in files},
                semantic_hash_version=flat['semantic_hash_version'])
