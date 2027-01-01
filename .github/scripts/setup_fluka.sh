#!/usr/bin/env bash
set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/activate_benchmark.sh"
test "$CONDA_PREFIX" = "$BENCH_ENV"
python --version
echo "CC=$CC"; echo "CXX=$CXX"; echo "FC=$FC"
"$CC" -dumpversion
"$CXX" -dumpversion
"$FC" -dumpversion
: "${XCOLL_FLUKA_ROOT:?Set XCOLL_FLUKA_ROOT in GitHub Actions variables}"
: "${XCOLL_FLUKA_SERVER:?Set XCOLL_FLUKA_SERVER in GitHub Actions variables}"
: "${XCOLL_FLUKAIO_LIB:?Set XCOLL_FLUKAIO_LIB in GitHub Actions variables}"
: "${XCOLL_LINEBUILDER_ROOT:?Set XCOLL_LINEBUILDER_ROOT in GitHub Actions variables}"
# rfluka requires an unprefixed gfortran executable,
# independently of the Conda compiler used for Xcoll.
command -v gfortran || {
    echo "FLUKA requires gfortran on PATH."
    echo "On AlmaLinux: sudo dnf install gcc-gfortran"
    exit 1
}
gfortran --version
python -m benchmarks.xcoll.setup_external fluka
