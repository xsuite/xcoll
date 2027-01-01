#!/usr/bin/env bash
set -euo pipefail

work="$RUNNER_TEMP/xcoll-external-pr-${GITHUB_RUN_ID}-${GITHUB_RUN_ATTEMPT}"
for env in "$work"/base-env "$work"/candidate-env; do
  if [ -d "$env/conda-meta" ]; then
    "$MINIFORGE_ROOT/bin/mamba" env remove --yes --prefix "$env" || true
  fi
done
rm -rf -- "$work" "$RUNNER_TEMP/xcoll-external-pr-context-${GITHUB_RUN_ID}-${GITHUB_RUN_ATTEMPT}"
