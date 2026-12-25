#!/usr/bin/env bash
set -euo pipefail

python -m venv "$RUNNER_TEMP/xcoll-physics-resolver"
source "$RUNNER_TEMP/xcoll-physics-resolver/bin/activate"
python -m pip install --upgrade pip
python "$GITHUB_WORKSPACE/harness/.github/ci/resolve_physics_env.py"
