#!/usr/bin/env bash
set -euo pipefail

: "${PAGES_ARTIFACT_ID:?Pages upload did not return an artefact ID}"
for attempt in {1..12}; do
  if timeout 10s gh api --method GET \
      "repos/$GITHUB_REPOSITORY/actions/runs/$GITHUB_RUN_ID/artifacts" \
      -f name="$PAGES_ARTIFACT_NAME" \
      --jq '.artifacts[] | select(.expired == false) | .id' \
      | grep -Fx "$PAGES_ARTIFACT_ID"; then
    echo "Pages artefact is visible; allowing time for deployment metadata to propagate."
    sleep 15
    exit 0
  fi
  echo "Waiting for Pages artefact (attempt $attempt/12)..."
  sleep 5
done
echo "::error::Pages artefact metadata did not become available."
exit 1
