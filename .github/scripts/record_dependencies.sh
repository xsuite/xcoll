#!/usr/bin/env bash
set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/activate_benchmark.sh"
if [[ -n ${BENCH_ENV:-} ]]; then
    python --version > benchmark-dependencies.txt
    "$MINIFORGE_ROOT/bin/$1" list --prefix "$BENCH_ENV" --explicit > benchmark-conda-spec.txt
    if [[ $1 == conda ]]; then
        echo "CC=$CC"
        "$CC" --version
    fi
else
    : > benchmark-dependencies.txt
fi
python -m pip freeze >> benchmark-dependencies.txt
if [[ -f benchmarks/xcoll/dependencies.py || -f benchmarks/perf/dependencies.py ]]; then
    bash "$(dirname "${BASH_SOURCE[0]}")/run_xcoll_module.sh" dependencies >> benchmark-dependencies.txt
fi
