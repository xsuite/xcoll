#!/usr/bin/env bash
set -euo pipefail

if [[ -n ${BENCH_ENV:-} ]]; then
    if [[ -d "$BENCH_ENV/conda-meta" ]]; then
        "$MINIFORGE_ROOT/bin/$1" env remove --yes --prefix "$BENCH_ENV" || true
    fi
    rm -rf -- "$BENCH_ENV"
    if [[ $1 == mamba ]]; then
        rm -rf -- "${BENCH_ENV}-state"
    fi
fi
