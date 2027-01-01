#!/usr/bin/env bash
set -euo pipefail

source "$RUNNER_TEMP/xcoll-pr-$1/bin/activate"
bash "$(dirname "${BASH_SOURCE[0]}")/run_benchmarks.sh" full
