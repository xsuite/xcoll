#!/usr/bin/env bash
set -euo pipefail

# Run the helper belonging to the measured checkout, including older PR bases.
module=$1
shift
if [[ -f benchmarks/xcoll/$module.py ]]; then
    exec python -m "benchmarks.xcoll.$module" "$@"
else
    exec python -m "benchmarks.perf.$module" "$@"
fi
