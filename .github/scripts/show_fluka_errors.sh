#!/usr/bin/env bash
set -euo pipefail

if [ -d "$RUNNER_TEMP/xcoll-fluka-diagnostics" ]; then
  find "$RUNNER_TEMP/xcoll-fluka-diagnostics" \
    -name rfluka.log -print -exec tail -n 100 {} \;
fi
