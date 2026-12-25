#!/usr/bin/env bash
set -euo pipefail

python .github/dashboard/report.py benchmark-history/runs \
    --config benchmarks/xcoll/metrics.toml --online --pr-runs benchmark-history/pr-runs \
    -o _site/index.html "$@"
