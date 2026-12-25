#!/usr/bin/env bash
set -euo pipefail

source "$RUNNER_TEMP/xcoll-pr-base/bin/activate"
PYTHONPATH=.github python -m ci.pr_compare \
  --base "$GITHUB_WORKSPACE/baseline/benchmarks/results" \
  --candidate "$GITHUB_WORKSPACE/candidate/benchmarks/results" \
  --scheduled "$RUNNER_TEMP/xcoll-pr-physics.json.gz" \
  --base-sha "$(git -C "$GITHUB_WORKSPACE/baseline" rev-parse HEAD)" \
  --candidate-sha "$(git -C "$GITHUB_WORKSPACE/candidate" rev-parse HEAD)" \
  --pr-number "$PR_NUMBER" \
  --branch "$HEAD_BRANCH" \
  --head-sha "$HEAD_SHA" \
  --run-id "$GITHUB_RUN_ID" --attempt "$GITHUB_RUN_ATTEMPT" \
  --json-output "$GITHUB_WORKSPACE/pr-comparison.json" \
  --output "$GITHUB_WORKSPACE/pr-comparison.md"
cat "$GITHUB_WORKSPACE/pr-comparison.md" >> "$GITHUB_STEP_SUMMARY"
