#!/usr/bin/env bash
set -euo pipefail

: "${RUNNER_TEMP:?}" "${GITHUB_RUN_ID:?}" "${GITHUB_RUN_ATTEMPT:?}"
rm -rf -- "$RUNNER_TEMP/xcoll-job-cache-${GITHUB_RUN_ID}-${GITHUB_RUN_ATTEMPT}"
df -h "$RUNNER_TEMP"
