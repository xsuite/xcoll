"""Apply the suite's documented exclusions to raw and archived measurements."""
from .metrics import observables


def invalid_observables(name, observed, config):
    rule = config.get('invalid_measurements', {}).get(name)
    if rule and (observed or {}).get(rule['observable']) == rule['equals']:
        return rule['reason']
    return None


def invalid_measurement(entry, config):
    name = entry.get('fullname') or entry.get('name')
    if name in config.get('invalid_measurements', {}):
        return invalid_observables(name, observables(entry, config), config)
    return None


def invalid_status(reason):
    return {'status': 'INVALID', 'summary': reason, 'details': []}
