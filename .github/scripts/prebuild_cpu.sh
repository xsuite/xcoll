#!/usr/bin/env bash
set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/activate_benchmark.sh"
python -m benchmarks.perf.prebuild_cpu --skip-tpsa --skip-synrad --n-threads "${COMPILE_WORKERS:-2}"
