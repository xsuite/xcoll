#!/usr/bin/env bash
set -euo pipefail

python "$GITHUB_WORKSPACE/harness/.github/ci/select_physics_reference.py"
