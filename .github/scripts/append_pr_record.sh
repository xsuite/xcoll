#!/usr/bin/env bash
set -euo pipefail

git config user.name 'github-actions[bot]'
git config user.email '41898282+github-actions[bot]@users.noreply.github.com'
if git ls-remote --exit-code --heads origin benchmark-results >/dev/null; then
  git fetch origin benchmark-results
  git switch -C benchmark-results FETCH_HEAD
else
  git switch --orphan benchmark-results
fi
target="pr-runs/$PR_NUMBER/$SOURCE_RUN-$SOURCE_ATTEMPT.json"
if [ ! -e "$target" ]; then
  mkdir -p "$(dirname "$target")"
  cp -- "$RECORD" "$target"
  git add "$target"
  git commit -m "PR #$PR_NUMBER benchmark record $SOURCE_RUN/$SOURCE_ATTEMPT"
  git push origin HEAD:benchmark-results
fi
echo 'published=true' >> "$GITHUB_OUTPUT"
