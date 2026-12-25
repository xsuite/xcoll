#!/usr/bin/env bash
set -euo pipefail

engine=$1
prefix=$2
case "$engine" in
    fluka)
        packages=(python=3.12 pip make cmake meson ninja gcc_linux-64 gxx_linux-64 gfortran_linux-64)
        ;;
    geant4)
        packages=(python=3.14 pip bdsim-g4 make cmake 'hdf5>=2,<3=nompi_*' 'expat=2.8.1' cxx-compiler)
        ;;
    *) echo "Unknown external engine: $engine" >&2; exit 2 ;;
esac
"$MINIFORGE_ROOT/bin/mamba" create --yes --prefix "$prefix" \
    --override-channels --channel conda-forge "${packages[@]}"
