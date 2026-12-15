#!/bin/bash
# Build BDSIM with its python bindings, including everything needed for it: a
# micromamba installation, a conda environment with the dependencies of BDSIM, and
# BDSIM itself. A finished build is reused (it is cached per BDSIM commit and
# configuration). Used by the BDSIM benchmarks on the CERN runner
# (xcoll-performance-bdsim.yml, and the bdsim engine of
# xcoll-performance-external-pr.yml), but it works the same locally:
#
#     .github/scripts/build-bdsim.sh
#     source ~/.cache/xcoll-bdsim/<key>/activate.sh  # the exact path is printed
#
# activate.sh activates the conda environment and sets up BDSIM (PATH, libraries,
# python bindings); then install xsuite, xcoll, and rpyc with pip (preferably in a
# virtual environment with --system-site-packages, to keep the build untouched).
#
# xcoll needs the link changes that are not in a BDSIM release yet
# (BDSLinkTrackerInterface.XcollLinkAPIVersion), so BDSIM is built from a commit of
# the branch with these changes.
# TODO: once BDSIM is released with these changes, install bdsim-g4 from conda-forge
#     instead (as in xcoll-performance-geant4.yml), and remove this script.
#
# Environment:
#   BDSIM_CACHE_ROOT  Folder for the build (default: ~/.cache/xcoll-bdsim, or
#                     $XDG_CACHE_HOME/xcoll-bdsim). Only the build that is needed
#                     now is kept: other builds made by this script in this folder
#                     are removed (nothing else is touched).
#   BDSIM_REPO        BDSIM git repository (default: the fork with the link changes)
#   BDSIM_REF         Commit SHA, branch, or tag to build (default: the pinned commit
#                     below). A branch or tag is resolved to its current commit.
#   BDSIM_BUILD_JOBS  Number of parallel compile jobs (default: number of CPUs)
#   GITHUB_ENV        If set, BDSIM_CACHE (the build folder) is exported to it

set -euo pipefail

BDSIM_CACHE_ROOT="${BDSIM_CACHE_ROOT:-${XDG_CACHE_HOME:-$HOME/.cache}/xcoll-bdsim}"
# Branch xcoll-link-upstream, with XcollLinkAPIVersion = 1
BDSIM_REPO="${BDSIM_REPO:-https://github.com/bjlindst/bdsim.git}"
BDSIM_REF="${BDSIM_REF:-f4dfbcf33bdbfe4945adb837f71a5d42dd17fcf2}"
BDSIM_BUILD_JOBS="${BDSIM_BUILD_JOBS:-$(nproc)}"

# A branch or tag is resolved to a commit, such that the cache key is exact
if ! [[ "$BDSIM_REF" =~ ^[0-9a-f]{40}$ ]]; then
    resolved=$(git ls-remote "$BDSIM_REPO" "refs/heads/$BDSIM_REF" "refs/tags/$BDSIM_REF^{}" \
                                           "refs/tags/$BDSIM_REF" | head -n 1 | cut -f1)
    if [ -z "$resolved" ]; then
        echo "::error::Cannot find '$BDSIM_REF' in $BDSIM_REPO (give a full commit SHA, branch, or tag)"
        exit 1
    fi
    echo "Resolved BDSIM $BDSIM_REF to $resolved"
    BDSIM_REF="$resolved"
fi

# Conda packages: the dependencies of bdsim-g4 (which is removed again afterwards,
# keeping its dependencies), and what is needed to build BDSIM and its bindings
conda_packages=(python=3.12 bdsim-g4 cmake make bison flex expat c-compiler cxx-compiler)
pip_packages=(pybind11)
cmake_options=(
    -DCMAKE_BUILD_TYPE=RelWithDebInfo
    -DUSE_PYTHON_BINDINGS=ON -DUSE_GDML=ON -DUSE_GZSTREAM=ON
    -DBDSIM_BUILD_STATIC_LIBS=OFF -DBDSIM_BUILD_TEST_PROGRAMS=OFF
    -DUSE_AWAKE=OFF -DUSE_BOOST=OFF -DUSE_CUSTOM_CHANNELLING=OFF -DUSE_DICOM=OFF
    -DUSE_EVENT_DISPLAY=OFF -DUSE_GEANT4_EMD_ID=OFF -DUSE_HEPMC3=OFF
    -DUSE_HEPMC3_ROOTIO=OFF -DUSE_ROOT_DOUBLE_OUTPUT=OFF -DUSE_SIXTRACKLINK=OFF
)
# Bump this when changing anything in this script that affects the build
build_recipe=1

key=$(printf '%s\n' "$build_recipe" "$BDSIM_REPO" "$BDSIM_REF" "${conda_packages[@]}" \
                    "${pip_packages[@]}" "${cmake_options[@]}" | sha256sum | cut -c1-16)
cache="$BDSIM_CACHE_ROOT/$key"
if [ -n "${GITHUB_ENV:-}" ]; then
    echo "BDSIM_CACHE=$cache" >> "$GITHUB_ENV"
fi

if [ -f "$cache/.complete" ]; then
    echo "Using the cached BDSIM build in $cache ($BDSIM_REF)"
    echo "Activate it with:  source $cache/activate.sh"
    exit 0
fi

echo "Building BDSIM $BDSIM_REF from $BDSIM_REPO in $cache"
# Remove other (and unfinished) builds made by this script, recognised by their
# marker file; nothing else in BDSIM_CACHE_ROOT is touched
mkdir -p "$BDSIM_CACHE_ROOT"
for old in "$BDSIM_CACHE_ROOT"/*/; do
    if [ -f "$old/.bdsim-xcoll-build" ]; then
        echo "Removing old BDSIM build $old"
        rm -rf -- "$old"
    fi
done
mkdir -p "$cache/bin"
touch "$cache/.bdsim-xcoll-build"

# ---- micromamba -------------------------------------------------------------------
curl -fsSL https://micro.mamba.pm/api/micromamba/linux-64/latest \
    | tar -xj -C "$cache" bin/micromamba
export MAMBA_ROOT_PREFIX="$cache/micromamba"
mamba_bin="$cache/bin/micromamba"

# ---- conda environment ------------------------------------------------------------
"$mamba_bin" create --yes --prefix "$cache/env" --override-channels --channel conda-forge \
    "${conda_packages[@]}"
# Keep the dependencies of bdsim-g4, but not BDSIM itself (it is built below)
"$mamba_bin" remove --yes --prefix "$cache/env" --force bdsim-g4
# Activation hooks of conda packages (e.g. compilers, Geant4 data) are not written
# for `set -u`
set +u
eval "$("$mamba_bin" shell hook --shell bash)"
micromamba activate "$cache/env"
set -u
python -m pip install "${pip_packages[@]}"

# ---- BDSIM ------------------------------------------------------------------------
git clone --filter=blob:none --no-checkout "$BDSIM_REPO" "$cache/src"
git -C "$cache/src" checkout --detach "$BDSIM_REF"
cmake -S "$cache/src" -B "$cache/build" \
    -DROOTCINT_EXECUTABLE="$CONDA_PREFIX/bin/rootcling" \
    -DCMAKE_C_COMPILER="$CONDA_PREFIX/bin/x86_64-conda-linux-gnu-gcc" \
    -DCMAKE_CXX_COMPILER="$CONDA_PREFIX/bin/x86_64-conda-linux-gnu-g++" \
    -DCMAKE_EXE_LINKER_FLAGS="-Wl,--allow-shlib-undefined" \
    -DCMAKE_SHARED_LINKER_FLAGS="-Wl,--allow-shlib-undefined" \
    -DCMAKE_MODULE_LINKER_FLAGS="-Wl,--allow-shlib-undefined" \
    -DGeant4_PREFIX="$CONDA_PREFIX" \
    -DCMAKE_PREFIX_PATH="$CONDA_PREFIX" \
    -DCMAKE_INSTALL_PREFIX="$cache/install" \
    -Dpybind11_DIR="$(python -c 'import pybind11; print(pybind11.get_cmake_dir())')" \
    "${cmake_options[@]}"
cmake --build "$cache/build" --parallel "$BDSIM_BUILD_JOBS"
cmake --install "$cache/build"
rm -rf -- "$cache/build" "$cache/src" "$MAMBA_ROOT_PREFIX/pkgs"

# ---- activation script ------------------------------------------------------------
cat > "$cache/activate.sh" <<EOF
# Generated by build-bdsim.sh: activate the conda environment and set up BDSIM
# $BDSIM_REPO @ $BDSIM_REF
# Usage: source $cache/activate.sh
case \$- in *u*) _bdsim_nounset=1; set +u;; *) _bdsim_nounset=;; esac
export MAMBA_ROOT_PREFIX="$MAMBA_ROOT_PREFIX"
eval "\$("$mamba_bin" shell hook --shell bash)"
micromamba activate "$cache/env"
source "$cache/install/bin/bdsim.sh"
export PYTHONPATH="$cache/install/lib/bdsim-python\${PYTHONPATH:+:\$PYTHONPATH}"
export BDSIM_COMMIT="$BDSIM_REF"
[ -n "\$_bdsim_nounset" ] && set -u
unset _bdsim_nounset
EOF

# ---- check ------------------------------------------------------------------------
(
    set +u
    source "$cache/activate.sh"
    bdsim --version
    python -c "import bdsim; print('BDSIM link API version', bdsim.BDSLinkTrackerInterface.XcollLinkAPIVersion)"
)

touch "$cache/.complete"
echo "Built BDSIM in $cache"
echo "Activate it with:  source $cache/activate.sh"
