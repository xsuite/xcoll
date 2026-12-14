"""Reviewed invalid historical measurements; never rewrite raw history.

Commit 5d009a3c added a 10 s sleep and replaced the CFC-hit loss
fraction by zero. The benchmark asserts a strictly positive loss count,
so zero is an unambiguous invalidity signature, even in compact snapshots.
Keep the policy narrowly scoped to this exact workload.
"""

CFC_HIT = 'bench_everest.py::bench_collimator_cfc_hit_1M'
REASON = ('Invalid CFC-hit measurement: debug code added a 10 s delay and '
          'overwrote lost_fraction with zero (commit 5d009a3c).')


def invalid_observables(name, observed):
    return REASON if name == CFC_HIT and (observed or {}).get('lost_fraction') == 0 else None


def invalid_measurement(entry, config):
    from .metrics import observables
    name = entry.get('fullname') or entry.get('name')
    if name != CFC_HIT:
        return None
    return invalid_observables(name, observables(entry, config))


def invalid_status(reason):
    return {'status': 'INVALID', 'summary': reason, 'details': []}
