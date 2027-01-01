#!/usr/bin/env bash
set -euo pipefail

mkdir -p "$RUNNER_TEMP/xcoll-pr-artifact"
gh run download "$RUN_ID" --repo "$GITHUB_REPOSITORY" \
  --name "xcoll-pr-comparison-${RUN_ID}-${ATTEMPT}" \
  --dir "$RUNNER_TEMP/xcoll-pr-artifact"
test -f "$RUNNER_TEMP/xcoll-pr-artifact/pr-comparison.json"
test "$(stat -c %s "$RUNNER_TEMP/xcoll-pr-artifact/pr-comparison.json")" -le 3000000
