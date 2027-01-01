#!/usr/bin/env bash
set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/activate_benchmark.sh"
test "$CONDA_PREFIX" = "$BENCH_ENV"
python --version
geant4-config --version
bdsim --version
python -m benchmarks.xcoll.setup_external geant4
