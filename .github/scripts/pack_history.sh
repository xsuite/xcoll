#!/usr/bin/env bash
set -euo pipefail

PYTHONPATH=.github python -m ci.history \
  --input downloaded/benchmarks/results \
  --output "$RUNNER_TEMP/xcoll-packed" \
  --run-id "$GITHUB_RUN_ID" --attempt "$GITHUB_RUN_ATTEMPT" \
  --workflow-created-at "$(gh api "repos/$GITHUB_REPOSITORY/actions/runs/$GITHUB_RUN_ID" --jq .created_at)" \
  --sha "$SOURCE_SHA" --branch "$SOURCE_BRANCH" \
  --profile "$PROFILE" --trigger "$SOURCE_TRIGGER" --physical-host "$PHYSICAL_HOST" \
  --dependencies downloaded/benchmark-dependencies.txt \
  > "$RUNNER_TEMP/packed-file.txt"
