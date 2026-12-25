"""Resolve one dependency lock for all jobs in the PR physics matrix."""
import json
import os
import re
import subprocess
import sys
from pathlib import Path

tmp = Path(os.environ['RUNNER_TEMP'])
manifest = Path('../harness/tests/data/everest_physics_reference/reference.json')
reference = json.loads(manifest.read_text())['deps']
core = {name: v for name, v in reference.items() if name != 'xsuite'}
scientific = {name: core[name] for name in ('numpy', 'scipy', 'pandas')}
prefer_prebuilt = 'xsuite' in reference and 'xfields' in reference
constraints = tmp / 'physics-preferences.txt'
report = tmp / 'physics-resolution.json'
lock = tmp / 'physics-lock.txt'

# A failed dry run leaves the venv untouched. Relax the coupled Xsuite
# components together; keep the numerical stack pinned if possible.
# Prefer matching release metadata for prebuilding, but never require
# a published xsuite release just to test a development checkout.
attempts = []
for label, pins in [('reference', core), ('scientific', scientific),
                    ('unconstrained', {})]:
    if prefer_prebuilt:
        suite_pins = dict(pins)
        if label == 'reference':
            suite_pins['xsuite'] = reference['xsuite']
        attempts.append((label + ' with xsuite', suite_pins, True))
    attempts.append((label + ' without xsuite', pins, False))

for label, pins, with_xsuite in attempts:
    print(f'::group::Resolve physics environment: {label}', flush=True)
    constraints.write_text(''.join(f'{n}=={v}\n' for n, v in sorted(pins.items())))
    report.unlink(missing_ok=True)
    cmd = [sys.executable, '-m', 'pip', 'install', '--dry-run',
           '--ignore-installed', '--report', str(report),
           '--only-binary=xsuite', '-c', str(constraints),
           '-e', '.[tests,benchmarks]', 'cython', *sorted(core)]
    if with_xsuite:
        cmd.append('xsuite')
    result = subprocess.run(cmd, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True)
    print(result.stdout, flush=True)
    print('::endgroup::', flush=True)
    if result.returncode == 0:
        break
    # Do not silently downgrade build/network errors into conflicts.
    if not any(s in result.stdout for s in ('ResolutionImpossible',
                                           'No matching distribution found')):
        raise SystemExit(result.returncode)
    print(f'::warning::Physics environment could not resolve {label}.', flush=True)
else:
    raise SystemExit('No compatible physics environment could be resolved.')

resolved = {}
for item in json.loads(report.read_text())['install']:
    metadata = item['metadata']
    name = re.sub(r'[-_.]+', '-', metadata['name']).lower()
    version = metadata['version']
    if name == 'xcoll':
        continue  # The verified merge checkout is installed editable.
    if not re.fullmatch(r'[a-z0-9]+(?:-[a-z0-9]+)*', name):
        raise ValueError(f'Invalid resolved package name: {name}')
    if not re.fullmatch(r'[0-9][A-Za-z0-9.+!_-]*', version):
        raise ValueError(f'Invalid resolved package version: {version}')
    resolved[name] = version
lock.write_text(''.join(f'{n}=={v}\n' for n, v in sorted(resolved.items())))
print(f'Resolved physics environment ({label}):\n{lock.read_text()}')
for name, version in sorted(reference.items()):
    actual = resolved.get(name, 'not installed')
    if actual != version:
        print(f'::warning::Physics reference environment differs: '
              f'{name} {version} -> {actual}. Physics differences may originate upstream.')
artifact = f'xcoll-physics-environment-{os.environ["GITHUB_RUN_ID"]}-{os.environ["GITHUB_RUN_ATTEMPT"]}'
with Path(os.environ['GITHUB_OUTPUT']).open('a') as f:
    print(f'artifact={artifact}', file=f)
