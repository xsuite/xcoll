#!/usr/bin/env bash
set -euo pipefail

test "$(git -C baseline rev-parse HEAD)" = "$BASE_SHA"
test "$(git -C candidate rev-parse HEAD)" = "$CANDIDATE_SHA"
test "$(git -C candidate rev-parse HEAD^1)" = "$BASE_SHA"
test "$(git -C candidate rev-parse HEAD^2)" = "$HEAD_SHA"
