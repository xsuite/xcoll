#!/usr/bin/env bash
# Trusted main orchestration; only administrator-reviewed PR code may run here.
set -euo pipefail
case "$ENGINE" in fluka|geant4|bdsim) ;; *) exit 2 ;; esac
case "$COMPILE_WORKERS" in 0|2) ;; *) exit 2 ;; esac
work="$RUNNER_TEMP/xcoll-external-pr-${GITHUB_RUN_ID}-${GITHUB_RUN_ATTEMPT}"
mkdir -p "$work"
base="$GITHUB_WORKSPACE/baseline"
candidate="$GITHUB_WORKSPACE/candidate"
control="$GITHUB_WORKSPACE/control"
ctx="$RUNNER_TEMP/xcoll-external-pr-context-${GITHUB_RUN_ID}-${GITHUB_RUN_ATTEMPT}/pr-context.json"
mamba="$MINIFORGE_ROOT/bin/mamba"
conda_exe="$MINIFORGE_ROOT/bin/conda"
export BENCHMARK_TESTBED="cern-openstack-xcoll-${ENGINE}-pr-paired"
# Prevent state reuse; the shared CERN concurrency group excludes daily jobs.
set +u
source "$MINIFORGE_ROOT/etc/profile.d/conda.sh"
set -u
activate() {
    set +u
    if [ "$ENGINE" = bdsim ]; then
        source "$1/bin/activate"
        set -u
        test "$VIRTUAL_ENV" = "$1"
    else
        conda activate "$1"
        set -u
        test "$CONDA_PREFIX" = "$1"
    fi
}
lock_options=()
if [ "$ENGINE" = bdsim ]; then
    # BDSIM is built from source until the xcoll link changes are released, and
    # cached on the machine (see .github/scripts/build-bdsim.sh). Base and candidate
    # share this one build, so their BDSIM installation is identical by construction:
    # each gets a disposable virtual environment on top of it.
    : "${BDSIM_CACHE_ROOT:?Missing BDSIM cache root}"
    GITHUB_ENV="$work/bdsim-build.env" bash "$control/.github/scripts/build-bdsim.sh"
    BDSIM_CACHE=$(sed -n 's/^BDSIM_CACHE=//p' "$work/bdsim-build.env")
    test -f "$BDSIM_CACHE/activate.sh"
    source "$BDSIM_CACHE/activate.sh"
    # The BDSIM version alone does not identify a develop build: add the commit
    BENCHMARK_BDSIM_VERSION="$(bdsim --version | tail -n 1 | tr -d '\r') (${BDSIM_COMMIT:0:12})"
    export BENCHMARK_BDSIM_VERSION
    micromamba env export --prefix "$BDSIM_CACHE/env" --explicit > "$work/conda-spec.txt"
    # Same inventory format as conda (micromamba wraps the list in "packages")
    micromamba list --prefix "$BDSIM_CACHE/env" --json \
        | python -c 'import json, sys; json.dump(json.load(sys.stdin)["packages"], sys.stdout)' \
        > "$work/conda-inventory.json"
    python -m venv --system-site-packages "$work/base-env"
    python -m venv --system-site-packages "$work/candidate-env"
    extra=(cython rpyc)
    # Only lock what is installed in the virtual environment: the BDSIM environment
    # below it is shared (and its pip names can differ from the Conda names)
    lock_options=(--local)
elif [ "$ENGINE" = fluka ]; then
    packages=(python=3.12 pip make cmake meson ninja gcc_linux-64 gxx_linux-64 gfortran_linux-64)
    extra=(cython)
    command -v gfortran >/dev/null
    : "${XCOLL_FLUKA_ROOT:?Missing FLUKA root}" "${XCOLL_FLUKA_SERVER:?Missing FLUKA server}" \
      "${XCOLL_FLUKAIO_LIB:?Missing FlukaIO}" "${XCOLL_LINEBUILDER_ROOT:?Missing LineBuilder}"
else
    packages=(python=3.14 pip bdsim-g4 make cmake 'hdf5>=2,<3=nompi_*' 'expat=2.8.1' cxx-compiler)
    extra=(cython pybind11 rpyc)
fi
if [ "$ENGINE" != bdsim ]; then
    "$mamba" create --yes --prefix "$work/base-env" --override-channels --channel conda-forge "${packages[@]}"
    # Export a machine-readable lock from Conda, not Mamba's display-oriented
    # listing, which may contain non-package lines such as an environment prefix.
    "$conda_exe" list --prefix "$work/base-env" --explicit --md5 > "$work/conda-spec.txt"
    # Snapshot Conda-managed distributions before pip can modify or replace them.
    # A recreated candidate already has these exact Conda builds installed.
    "$conda_exe" list --prefix "$work/base-env" --json > "$work/conda-inventory.json"
    # Reject malformed or empty locks before doing any compilation or tracking.
    # Conda's explicit format allows comments, an @EXPLICIT marker, and package
    # URLs. In particular, a bare environment path must never become a MatchSpec.
    if ! awk '
        /^#/ || /^[[:space:]]*$/ { next }
        $0 == "@EXPLICIT" && !marker { marker = 1; next }
        marker && /^(https?|file):\/\// { packages++; next }
        { invalid = 1 }
        END { exit !(marker && packages && !invalid) }
    ' "$work/conda-spec.txt"; then
        echo "Invalid Conda explicit package lock: $work/conda-spec.txt" >&2
        exit 1
    fi
    # Recreate the exact Conda builds before spending time on the baseline.
    "$mamba" create --yes --prefix "$work/candidate-env" --file "$work/conda-spec.txt"
fi
activate "$work/base-env"
python -m pip install --upgrade pip
python -m pip install --upgrade xsuite
(cd "$base"; python -m pip install -e '.[benchmarks]' "${extra[@]}")
# pip freeze may include Conda's ephemeral feedstock paths (e.g. cffi @
# file:///home/conda/feedstock_root/...). Such entries must not be installed
# in the candidate. Only lock pip additions or actual pip replacements of
# packages from the Conda snapshot. Fail on other non-portable local sources.
python "$control/benchmarks/perf/pip_lock.py" \
    --conda-inventory "$work/conda-inventory.json" \
    --output "$work/pip-lock.txt" \
    --constraints "$work/pip-constraints.txt" "${lock_options[@]}"
# Record and reuse the exact package solve, not a second independent solve.
run_one() {
    local tree="$1" label="$2" env="$3"
    activate "$env"
    export XCOLL_PATH="$work/$label-state"
    cd "$tree"
    rm -rf benchmarks/results
    python -m benchmarks.perf.prebuild_cpu --skip-tpsa --skip-synrad --n-threads "$COMPILE_WORKERS" --clear-existing
    python -m benchmarks.perf.setup_external "$ENGINE"
    python -m pip freeze > "$work/$label-dependencies.txt"
    python -m benchmarks.perf.dependencies >> "$work/$label-dependencies.txt"
    (cd benchmarks; python -m pytest -m "$ENGINE" --basetemp="$work/$label-pytest")
    # pr_compare also rejects empty or multiple benchmark JSON files.
    test -n "$(find benchmarks/results -name '*.json' -print -quit)"
}
run_one "$base" base "$work/base-env"
activate "$work/candidate-env"
python -m pip install -c "$work/pip-constraints.txt" -r "$work/pip-lock.txt"
(cd "$candidate"; python -m pip install -c "$work/pip-constraints.txt" -e '.[benchmarks]' "${extra[@]}")
run_one "$candidate" candidate "$work/candidate-env"
# Compare from trusted orchestration using the base environment. Never recompute
# in the history publisher, and never publish through a write token on CERN.
activate "$work/base-env"
cd "$control"
branch=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["branch"])' "$ctx")
python -m benchmarks.perf.pr_compare \
    --profile "$ENGINE" --base "$base/benchmarks/results" --candidate "$candidate/benchmarks/results" \
    --base-sha "$BASE_SHA" --candidate-sha "$CANDIDATE_SHA" --head-sha "$HEAD_SHA" \
    --pr-number "$PR_NUMBER" --branch "$branch" --run-id "$GITHUB_RUN_ID" \
    --attempt "$GITHUB_RUN_ATTEMPT" --json-output "$work/pr-comparison.json" \
    --output "$work/pr-comparison.md"
cat "$work/pr-comparison.md" >> "$GITHUB_STEP_SUMMARY"
