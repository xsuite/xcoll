#!/usr/bin/env bash
set -euo pipefail

python -m venv "$RUNNER_TEMP/xcoll-pr-candidate"
source "$RUNNER_TEMP/xcoll-pr-candidate/bin/activate"
python -m pip install --upgrade pip
python -m pip install -r "$RUNNER_TEMP/xcoll-pr-lock.txt"
# Install candidate after Xsuite, just as in the main environment.
# Constraints prevent silent changes to the shared dependencies.
python -m pip install -c "$RUNNER_TEMP/xcoll-pr-lock.txt" -e '.[benchmarks]' cython
python -m pip freeze > benchmark-dependencies.txt
bash "$(dirname "${BASH_SOURCE[0]}")/run_xcoll_module.sh" dependencies >> benchmark-dependencies.txt
python -m benchmarks.perf.prebuild_cpu --skip-tpsa --skip-synrad --n-threads 2
