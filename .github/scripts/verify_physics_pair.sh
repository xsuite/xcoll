#!/usr/bin/env bash
set -euo pipefail

test "$(git -C candidate rev-parse HEAD)" = "$CANDIDATE_SHA"
test "$(git -C candidate rev-parse HEAD^1)" = "$BASE_SHA"
test "$(git -C candidate rev-parse HEAD^2)" = "$HEAD_SHA"
test "$(git -C harness rev-parse HEAD)" = "$TOOLS_SHA"
