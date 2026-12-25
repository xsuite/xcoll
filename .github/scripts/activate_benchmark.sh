#!/usr/bin/env bash
set -euo pipefail

# Sourced by steps shared between the CERN and GitHub-hosted runners.
if [[ -n ${BENCH_ENV:-} ]]; then
    set +u
    source "$MINIFORGE_ROOT/etc/profile.d/conda.sh"
    conda activate "$BENCH_ENV"
    set -u
fi
