#!/usr/bin/env bash
set -euo pipefail

"$MINIFORGE_ROOT/bin/conda" create --yes --prefix "$BENCH_ENV" \
  --override-channels --channel conda-forge \
  python=3.12 pip make cmake "gcc_linux-64=16.2" "gxx_linux-64=16.2"
