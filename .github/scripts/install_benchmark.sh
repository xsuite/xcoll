#!/usr/bin/env bash
set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/activate_benchmark.sh"
python -m pip install --upgrade pip
python -m pip install --upgrade xsuite
python -m pip install -e '.[benchmarks]' cython "$@"
