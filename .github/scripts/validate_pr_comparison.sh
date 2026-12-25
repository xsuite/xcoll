#!/usr/bin/env bash
set -euo pipefail

# The PR number, branch, and head revision come from untrusted data.
# Verify the revision really belonged to that PR through GitHub.
read -r PR HEAD_SHA BRANCH < <(python - "$RUNNER_TEMP/xcoll-pr-artifact/pr-comparison.json" <<'PYCODE'
import json, sys
from pathlib import Path
obj=json.loads(Path(sys.argv[1]).read_text())
pr=obj.get('pr')
head=obj.get('head_sha')
branch=obj.get('branch')
if type(pr) is not int or not 0 < pr < 1000000:
    raise SystemExit('Invalid PR number')
if not isinstance(head,str) or len(head)!=40 or any(c not in '0123456789abcdef' for c in head):
    raise SystemExit('Invalid PR head SHA')
if not isinstance(branch,str) or not branch or len(branch)>200 or any(c.isspace() for c in branch):
    raise SystemExit('Invalid PR branch')
print(pr,head,branch)
PYCODE
)
test "$BRANCH" = "$WORKFLOW_HEAD_BRANCH"
test "$(gh api "repos/$GITHUB_REPOSITORY/pulls/$PR" --jq '.base.ref')" = main
if ! gh api "repos/$GITHUB_REPOSITORY/commits/$HEAD_SHA/pulls" \
    --jq '.[].number' | grep -Fx "$PR"; then
  echo 'Artifact revision is not associated with the claimed PR.' >&2
  exit 1
fi
record=$(PYTHONPATH=.github python -m ci.pr_store \
  "$RUNNER_TEMP/xcoll-pr-artifact/pr-comparison.json" \
  --run-id "$RUN_ID" --attempt "$ATTEMPT" --pr "$PR" \
  --output "$RUNNER_TEMP/xcoll-pr-records")
echo "pr=$PR" >> "$GITHUB_OUTPUT"
echo "record=$record" >> "$GITHUB_OUTPUT"
