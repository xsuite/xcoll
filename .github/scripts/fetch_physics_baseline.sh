#!/usr/bin/env bash
set -euo pipefail

if git ls-remote --exit-code --heads origin benchmark-results >/dev/null; then
  git fetch --no-tags origin benchmark-results
  if ! git show FETCH_HEAD:baselines/cern-openstack-xcoll-vm-v1/full.json.gz > "$RUNNER_TEMP/xcoll-pr-physics.json.gz"; then
    rm -f "$RUNNER_TEMP/xcoll-pr-physics.json.gz"
    echo 'No scheduled CPU physics baseline exists yet.'
  fi
fi
