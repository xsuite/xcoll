#!/usr/bin/env bash
set -euo pipefail

: "${RUNNER_TEMP:?}" "${GITHUB_RUN_ID:?}" "${GITHUB_RUN_ATTEMPT:?}"
# All three reference profiles share the exclusive CERN runner.
for dir in "$RUNNER_TEMP"/xcoll-{perf,fluka,geant4}-*; do
    if [[ -d "$dir" ]]; then
        echo "Removing stale benchmark state: $dir"
        rm -rf -- "$dir"
    fi
done
env_dir="$RUNNER_TEMP/xcoll-$1-${GITHUB_RUN_ID}-${GITHUB_RUN_ATTEMPT}"
echo "BENCH_ENV=$env_dir" >> "$GITHUB_ENV"
if [[ $1 != perf ]]; then
    rm -rf -- benchmarks/results
    echo "XCOLL_PATH=${env_dir}-state" >> "$GITHUB_ENV"
fi
