"""Project-neutral benchmark metadata and observable specifications.

Each Xsuite package can supply its own metrics.toml. Neither the comparator
nor the HTML dashboard contains project-specific physics field names.
"""

from __future__ import annotations

import math
import tomllib
from pathlib import Path

from .paths import config_file

DEFAULT_CONFIG = config_file()


def load_config(path=None):
    path = Path(path) if path is not None else DEFAULT_CONFIG
    with path.open('rb') as f:
        data = tomllib.load(f)
    fields = data.get('comparison', {}).get('workload_fields', [])
    if not isinstance(fields, list) or not all(isinstance(v, str) for v in fields):
        raise ValueError('comparison.workload_fields must be a list of strings')
    aliases = data.get('comparison', {}).get('raw_hash_aliases', {})
    if not isinstance(aliases, dict) or not all(isinstance(v, str) for v in aliases.values()):
        raise ValueError('comparison.raw_hash_aliases must map hashes to hashes')
    specifications = data.get('observables', {})
    for name, spec in specifications.items():
        if 'absolute_tolerance' not in spec:
            raise ValueError(f'Missing absolute_tolerance for {name}')
        if spec['absolute_tolerance'] < 0 or spec.get('relative_tolerance', 0) < 0 or spec.get('binomial_sigmas', 0) < 0:
            raise ValueError(f'Negative tolerance for {name}')
    return {'fields': tuple(fields), 'observables': specifications, 'raw_hash_aliases': aliases}


def workload(entry, config):
    """Explicit nested workload wins; otherwise select the configured flat keys."""
    extra = entry.get('extra_info') or {}
    explicit = extra.get('workload')
    if explicit is not None:
        if not isinstance(explicit, dict):
            raise ValueError('extra_info.workload must be a mapping')
        return explicit
    return {name: extra.get(name) for name in config['fields']}


def comparison_signature(signature, config):
    """Normalise only explicitly reviewed legacy raw-hash equivalences.

    Keep the original workload dictionary for provenance and archived PRs.
    """
    aliases = config.get('raw_hash_aliases', {})
    return {key: aliases.get(value, value)
            if key.endswith('_sha256') and not key.endswith('_semantic_sha256')
            and isinstance(value, str) else value
            for key, value in signature.items()}


def workload_differences(left, right, config):
    """Compare recorded workloads, preferring semantic hashes when available.

    Semantic fingerprints are only comparable within the same explicit
    canonicalisation version. Otherwise fall back to reviewed raw hashes.
    """
    a, b = (comparison_signature(s, config) for s in (left, right))
    keys = a.keys() | b.keys()
    version = a.get('semantic_hash_version')
    same_version = (type(version) is int and version > 0
                    and type(b.get('semantic_hash_version')) is int
                    and version == b['semantic_hash_version'])
    missing = object()
    differences = []
    for key in sorted(keys):
        if key == 'semantic_hash_version':
            continue
        if key.endswith('_semantic_sha256'):
            raw = key.removesuffix('_semantic_sha256') + '_sha256'
            if raw in keys:
                continue  # Evaluated together with the raw fingerprint.
        field = key
        if key.endswith('_sha256') and not key.endswith('_semantic_sha256'):
            semantic = key.removesuffix('_sha256') + '_semantic_sha256'
            if (same_version and a.get(key) is not None and b.get(key) is not None
                    and a.get(semantic) is not None and b.get(semantic) is not None):
                field = semantic
        before, after = a.get(field, missing), b.get(field, missing)
        if before != after:
            old = '<missing>' if before is missing else repr(before)
            new = '<missing>' if after is missing else repr(after)
            differences.append(f'{field}: {old[:200]} -> {new[:200]}'[:500])
    # The trusted publisher bounds the size of physics details.
    if len(differences) > 50:
        differences = differences[:49] + [f'{len(differences) - 49} further differences']
    return tuple(differences)


def observables(entry, config):
    """Return measured values and tolerances, independent of domain names.

    A metric is included only when present in the benchmark output. Missing
    metrics in one of two runs are detected by the comparator.
    """
    extra = entry.get('extra_info') or {}
    embedded = extra.get('observables') or {}
    values = {}
    for name, spec in config['observables'].items():
        source = spec.get('source', name)
        value = embedded.get(name, extra.get(source))
        if value is None:
            continue
        try:
            value = float(value)
            denominator = spec.get('denominator')
            if denominator is not None and not (name in embedded and extra.get("observables_pre_normalized")):
                d = float(extra[denominator])
                if d <= 0 or not math.isfinite(d):
                    raise ValueError(f'Invalid denominator {denominator} for {name}')
                value /= d
        except (ValueError, TypeError, KeyError) as exc:
            raise ValueError(f'Invalid observable {name}: {exc}') from exc
        if not math.isfinite(value):
            raise ValueError(f'Non-finite observable: {name}')
        values[name] = value
    # Explicit observables are also supported for projects without a registered
    # flat-field source. Their tolerances still belong to the project config.
    return values


def limits(config, observed):
    return {key: {'absolute': float(config['observables'][key]['absolute_tolerance']),
                  'relative': float(config['observables'][key].get('relative_tolerance', 0))}
            for key in observed}


def too_different(a, b, spec):
    """Absolute tolerance plus relative tolerance times baseline magnitude."""
    return abs(b - a) > (float(spec['absolute_tolerance']) +
                         float(spec.get('relative_tolerance', 0)) * abs(a))
