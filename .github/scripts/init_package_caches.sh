#!/usr/bin/env bash
set -euo pipefail

# CERN benchmark jobs have exclusive use of this runner.
: "${RUNNER_TEMP:?}" "${GITHUB_RUN_ID:?}" "${GITHUB_RUN_ATTEMPT:?}"
rm -rf -- "$RUNNER_TEMP"/xcoll-job-cache-*
cache="$RUNNER_TEMP/xcoll-job-cache-${GITHUB_RUN_ID}-${GITHUB_RUN_ATTEMPT}"
mkdir -p "$cache"/{conda,pip,xdg}
{
    echo "CONDA_PKGS_DIRS=$cache/conda"
    echo "PIP_CACHE_DIR=$cache/pip"
    echo "XDG_CACHE_HOME=$cache/xdg"
} >> "$GITHUB_ENV"
df -h "$RUNNER_TEMP"
