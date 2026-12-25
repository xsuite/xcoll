#!/usr/bin/env bash
set -euo pipefail

test "$(git -C candidate rev-parse HEAD^1)" = "$(git -C baseline rev-parse HEAD)"
