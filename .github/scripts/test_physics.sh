#!/usr/bin/env bash
set -euo pipefail

source "$RUNNER_TEMP/xcoll-pr-physics/bin/activate"
export PYTHONPATH="$GITHUB_WORKSPACE/candidate"
# Run only the trusted physics harness; do not load unrelated tests or
# conftest hooks from either checkout. Import candidate Xcoll explicitly.
python -m pytest -c "$GITHUB_WORKSPACE/harness/tests/pytest.ini" \
  --noconftest --import-mode=importlib -o addopts='' \
  "$GITHUB_WORKSPACE/harness/tests/test_everest_physics_reference.py" -v \
  -k "$SELECTION" \
  --durations=0 \
  -o junit_logging=system-out -o junit_log_passing_tests=true \
  --junitxml="$RUNNER_TEMP/physics-pr.xml"
