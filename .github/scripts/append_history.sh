#!/usr/bin/env bash
set -euo pipefail

git config user.name 'github-actions[bot]'
git config user.email '41898282+github-actions[bot]@users.noreply.github.com'
reference_profile="$PROFILE"
if [ "$reference_profile" = quick ]; then reference_profile=full; fi
base_path="baselines/cern-openstack-xcoll-vm-v1/${reference_profile}.json.gz"
previous="$RUNNER_TEMP/previous-physics.json.gz"
previous_arg=()
has_history=false
if git ls-remote --exit-code --heads origin benchmark-results >/dev/null; then
  git fetch origin benchmark-results
  has_history=true
  if git show "FETCH_HEAD:${base_path}" > "$previous" 2>/dev/null; then
    previous_arg=(--previous "$previous")
  else
    rm -f "$previous"
  fi
fi
PYTHONPATH=.github python -m ci.rolling_physics "$(cat "$RUNNER_TEMP/packed-file.txt")" \
  "${previous_arg[@]}" \
  --baseline-out "$RUNNER_TEMP/current-physics.json.gz" \
  --history-out "$RUNNER_TEMP/compact-run.json"
if [ "$has_history" = true ]; then
  git switch -C benchmark-results FETCH_HEAD
else
  git switch --orphan benchmark-results
fi
mkdir -p runs
target="runs/run-${GITHUB_RUN_ID}-${GITHUB_RUN_ATTEMPT}.json"
test ! -e "$target" || { echo "Refusing to overwrite $target" >&2; exit 1; }
cp "$RUNNER_TEMP/compact-run.json" "$target"
git add "$target"
if [ "$SOURCE_TRIGGER" = schedule ] && [ -f "$RUNNER_TEMP/current-physics.json.gz" ]; then
  mkdir -p "$(dirname "$base_path")"
  cp "$RUNNER_TEMP/current-physics.json.gz" "$base_path"
  git add "$base_path"
fi
git commit -m "Benchmark run ${GITHUB_RUN_ID} attempt ${GITHUB_RUN_ATTEMPT}"
git push origin HEAD:benchmark-results
