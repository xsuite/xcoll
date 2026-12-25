#!/usr/bin/env bash
set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/activate_benchmark.sh"
case "$1" in
    quick) selection=quick ;;
    full) selection="not fluka and not geant4 and not gpu" ;;
    geant4|fluka) selection=$1 ;;
    *) echo "Unknown benchmark profile: $1" >&2; exit 2 ;;
esac
shift
# Older target revisions stored their cases directly in benchmarks/.
if [[ -d xcoll ]]; then
    set -- xcoll "$@"
fi
python -m pytest -m "$selection" "$@"
