"""Validate the pinned reference manifest before resolving the PR environment."""
import json
import os
import re
from pathlib import Path

base = Path('harness/tests/data/everest_physics_reference').resolve()
output = Path(os.environ['GITHUB_OUTPUT'])
manifest_path = base / 'reference.json'
if not manifest_path.is_file():
    raise ValueError('Missing committed physics reference: ' + str(manifest_path)
                     + '. CI will not generate one.')
# Fail before installing dependencies or compiling candidate kernels.
# The full pytest matrix validates the accepted reference's contents.
manifest = json.loads(manifest_path.read_text())
sha = manifest['sha']
if sha != os.environ['EXPECTED_REFERENCE_SHA']:
    raise ValueError('Reference SHA differs from pinned tooling manifest')
version = manifest['python']
deps = manifest['deps']
if not re.fullmatch(r'[0-9a-f]{40}', sha):
    raise ValueError('Invalid reference SHA')
if not re.fullmatch(r'3\.\d+\.\d+', version):
    raise ValueError('Invalid reference Python version')
required = {'xobjects', 'xtrack', 'xpart', 'xdeps', 'numpy', 'scipy', 'pandas'}
allowed = required | {'xsuite', 'xfields'}
if not required <= deps.keys() <= allowed:
    raise ValueError('Invalid reference dependency inventory')
if any(not re.fullmatch(r'[0-9][A-Za-z0-9.+!_-]*', v) for v in deps.values()):
    raise ValueError('Invalid pinned package version')
with output.open('a') as f:
    print(f'python={version}', file=f)
