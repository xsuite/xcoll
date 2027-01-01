#!/usr/bin/env bash
set -euo pipefail

python -m venv "$RUNNER_TEMP/xcoll-pr-base"
source "$RUNNER_TEMP/xcoll-pr-base/bin/activate"
python -m pip install --upgrade pip
python -m pip install --upgrade xsuite
python -m pip install -e '.[benchmarks]' cython
# Xsuite pins a released Xcoll; local editable Xcoll deliberately
# replaces it. Freeze everything else to use for the candidate.
python -m pip freeze --exclude xcoll > "$RUNNER_TEMP/xcoll-pr-lock.txt"
python -m pip freeze > benchmark-dependencies.txt
bash "$(dirname "${BASH_SOURCE[0]}")/run_xcoll_module.sh" dependencies >> benchmark-dependencies.txt
python -m benchmarks.perf.prebuild_cpu --skip-tpsa --skip-synrad --n-threads 2
