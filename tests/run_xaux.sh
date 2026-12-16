#!/usr/bin/env bash
# Run the Xcoll auxiliary tests on multiple Python versions, in fresh environments.
# Usage: bash tests/test_xaux.sh --help
set -uo pipefail

usage() {
    cat <<'HELP'
Usage: bash tests/test_xaux.sh [options] [-- pytest arguments...]

  --versions LIST      Space- or comma-separated Python versions
                       (default: 3.11 3.12 3.13 3.14).
  --afs-test-dir DIR   Writable AFS scratch parent (or 'none').
  --eos-test-dir DIR   Writable EOS scratch parent (or 'none').
  --local-only         Do not run real AFS/EOS tests.
  --help               Show this help.

Scratch parent precedence: explicit option, XCOLL_TEST_AFS_DIR / XCOLL_TEST_EOS_DIR,
then the current user's CERN AFS / EOS directory if accessible and writable.
The pytest fixtures create unique children; no shared test directory is reused.

Uses uv if available (downloads missing Python versions as necessary).
Otherwise uses installed python3.X interpreters and the standard venv module.
No pre-existing environments are required. Environments and test working
files are temporary; logs are retained under /tmp. Each version is tested
separately, and the script returns nonzero if any version fails.
HELP
}

versions=(3.11 3.12 3.13 3.14)
afs_dir=${XCOLL_TEST_AFS_DIR:-}
eos_dir=${XCOLL_TEST_EOS_DIR:-}
local_only=false
extra=()
while (($#)); do
    case "$1" in
        --versions)
            if (($# < 2)); then usage >&2; exit 2; fi
            read -r -a versions <<< "${2//,/ }"
            shift 2 ;;
        --afs-test-dir)
            if (($# < 2)); then usage >&2; exit 2; fi
            afs_dir=$2; shift 2 ;;
        --eos-test-dir)
            if (($# < 2)); then usage >&2; exit 2; fi
            eos_dir=$2; shift 2 ;;
        --local-only) local_only=true; shift ;;
        --help|-h) usage; exit 0 ;;
        --) shift; extra=("$@"); break ;;
        *) printf 'Unknown option: %s\n' "$1" >&2; usage >&2; exit 2 ;;
    esac
done
if ((${#versions[@]} == 0)); then echo 'No Python versions specified.' >&2; exit 2; fi
for version in "${versions[@]}"; do
    if [[ ! $version =~ ^3\.[0-9]+(\.[0-9]+)?$ ]]; then
        printf 'Invalid Python version: %s\n' "$version" >&2; exit 2
    fi
done

# Resolve relative overrides before switching to local temporary storage.
tests_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P) || exit 1
repo_dir=$(cd -- "$tests_dir/.." && pwd -P) || exit 1
if [[ ! -f $repo_dir/pyproject.toml || ! -d $tests_dir/xaux ]]; then
    echo 'Place this script in the Xcoll tests directory.' >&2; exit 2
fi
user=$(id -un) || exit 1

choose_dir() {
    local value=$1 default=$2 kind=$3
    if [[ $value == none ]]; then
        return 0
    elif [[ -n $value ]]; then
        if [[ ! -d $value || ! -w $value || ! -x $value ]]; then
            printf '%s scratch directory is not accessible/writable: %s\n' "$kind" "$value" >&2
            return 1
        fi
        (cd -- "$value" && pwd -P)
    elif [[ -d $default && -w $default && -x $default ]]; then
        (cd -- "$default" && pwd -P)
    fi
}

if $local_only; then
    afs_dir=none; eos_dir=none
fi
afs_dir=$(choose_dir "$afs_dir" "${XCOLL_AFS_ROOT:-/afs}/cern.ch/user/${user:0:1}/$user" AFS) || exit 2
eos_dir=$(choose_dir "$eos_dir" "/eos/user/${user:0:1}/$user" EOS) || exit 2
fs_args=()
if [[ -n $afs_dir ]]; then fs_args+=(--afs-test-dir "$afs_dir"); fi
if [[ -n $eos_dir ]]; then fs_args+=(--eos-test-dir "$eos_dir"); fi
printf 'AFS scratch parent: %s\nEOS scratch parent: %s\n' "${afs_dir:-disabled}" "${eos_dir:-disabled}"

# Keep venvs and pytest's temporary directories on local disk, even when the
# checkout or HOME is on AFS. The report directory is retained for diagnosis.
work=$(mktemp -d /tmp/xcoll-xaux.XXXXXXXX) || exit 1
mkdir -p "$work/venvs" "$work/runs" || exit 1
trap 'rm -rf -- "$work/venvs" "$work/runs"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
printf 'Logs: %s\n' "$work"
if command -v uv >/dev/null 2>&1; then
    manager=uv
else
    manager=venv
    echo 'uv not found: using installed Python interpreters.'
    echo 'Install uv separately if you want automatic Python downloads.'
fi

run_version() (
    local version=$1 envdir=$work/venvs/$1 rundir=$work/runs/$1 interpreter
    # Do not let an active environment or user Xcoll configuration leak in.
    unset PYTHONPATH PYTHONHOME VIRTUAL_ENV PYTEST_ADDOPTS
    unset XCOLL_CONFIG_PATH XCOLL_CONFIG_FILE XCOLL_LIB_PATH XCOLL_DATA_PATH
    unset XCOLL_FEDB_PATH XCOLL_FEDB_READONLY XCOLL_TEST_AFS_DIR XCOLL_TEST_EOS_DIR
    export XCOLL_PATH="$rundir/xcoll"
    mkdir -p "$rundir" || exit 1
    cd -- "$rundir" || exit 1

    if [[ $manager == uv ]]; then
        uv venv --python "$version" "$envdir" || exit 1
        uv pip install --python "$envdir/bin/python" -e "$repo_dir[tests]" || exit 1
    else
        interpreter=$(command -v "python${version%.*}" 2>/dev/null || true)
        # For a major.minor request, use the matching executable directly.
        if [[ $version =~ ^3\.[0-9]+$ ]]; then
            interpreter=$(command -v "python$version" 2>/dev/null || true)
        fi
        if [[ -z $interpreter ]]; then
            printf 'Python %s unavailable. Install uv or the interpreter.\n' "$version" >&2
            exit 1
        fi
        "$interpreter" -c 'import sys; v=tuple(map(int, sys.argv[1].split("."))); sys.exit(sys.version_info[:len(v)] != v)' "$version" || exit 1
        "$interpreter" -m venv "$envdir" || exit 1
        "$envdir/bin/python" -m pip install -e "$repo_dir[tests]" || exit 1
    fi
    "$envdir/bin/python" -VV || exit 1
    # Disable the normal heavyweight test options. Keep remote tests serial.
    # Add tests/ to the import path for the parent conftest's helper modules.
    export PYTHONPATH="$tests_dir"
    "$envdir/bin/python" -m pytest -c "$tests_dir/pytest.ini" -o addopts= \
        -n 0 -ra -vv --basetemp "$rundir/pytest-tmp" \
        "$tests_dir/xaux" "${fs_args[@]}" "${extra[@]}"
)

failed=0
summary=()
for version in "${versions[@]}"; do
    printf '\n========== Python %s ==========\n' "$version"
    if run_version "$version" 2>&1 | tee "$work/python-$version.log"; then
        summary+=("Python $version: PASS")
    else
        failed=1
        summary+=("Python $version: FAIL (see $work/python-$version.log)")
    fi
    rm -rf -- "$work/venvs/$version" "$work/runs/$version"
done
printf '\n========== Summary ==========\n'
printf '%s\n' "${summary[@]}"
printf 'Logs retained in %s\n' "$work"
exit "$failed"
