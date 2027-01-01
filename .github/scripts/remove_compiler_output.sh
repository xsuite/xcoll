#!/usr/bin/env bash
set -euo pipefail

rm -rf -- "$RUNNER_TEMP/xcoll-compiler-output-$GITHUB_RUN_ID-$GITHUB_RUN_ATTEMPT"
