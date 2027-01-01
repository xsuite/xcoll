#!/usr/bin/env bash
set -euo pipefail

python -m venv "$RUNNER_TEMP/xcoll-pr-physics"
source "$RUNNER_TEMP/xcoll-pr-physics/bin/activate"
python -m pip install --upgrade pip
# Every matrix job uses the same resolution; install Xcoll from the
# candidate checkout, never the published release.
python -m pip install --only-binary=xsuite \
  -r "$RUNNER_TEMP/physics-environment/physics-lock.txt" \
  -e '.[tests,benchmarks]'
python -m pip check
python -m pip freeze --all | tee "$RUNNER_TEMP/physics-installed.txt"
