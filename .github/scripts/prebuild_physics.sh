#!/usr/bin/env bash
set -euo pipefail

source "$RUNNER_TEMP/xcoll-pr-physics/bin/activate"
# Xsuite and Xfields are optional in a developer's reference environment.
# Use forced JIT in that case rather than failing the physics test.
if ! python -c 'import importlib.util as u, sys; sys.exit(not all(u.find_spec(p) is not None for p in ("xsuite", "xfields")))'; then
  echo 'Xsuite or Xfields not installed; using forced JIT compilation.'
  echo 'use_prebuilt=0' >> "$GITHUB_OUTPUT"
  exit 0
fi
# Use the reviewed helper, but compile only the candidate package.
export PYTHONPATH="$GITHUB_WORKSPACE/candidate"
python - <<'PYCODE'
import os
from pathlib import Path
import xcoll
candidate = (Path(os.environ['GITHUB_WORKSPACE']) / 'candidate').resolve()
source = Path(xcoll.__file__).resolve()
if not source.is_relative_to(candidate):
    raise RuntimeError(f'Expected candidate Xcoll, imported {source}')
print(f'Compiling candidate Xcoll from {source}')
PYCODE
python "$GITHUB_WORKSPACE/harness/benchmarks/perf/prebuild_cpu.py" \
  --skip-tpsa \
  --skip-synrad \
  --n-threads 2 \
  --clear-existing
echo 'use_prebuilt=1' >> "$GITHUB_OUTPUT"
