#!/bin/bash
# Build KORPM with CMake (replaces the old loop over the Eclipse CDT
# Release_* makefiles). Any extra arguments are forwarded to cmake, e.g.
#   ./compile_korpm.sh                      # GCC build (default)
#   ./compile_korpm.sh -DKORPM_INTEL=ON     # Intel oneAPI (icpx) build
#   ./compile_korpm.sh -DKORPM_BUILD_OPT=ON # also build korpm_opt (needs NLopt)
# Environment overrides:
#   KORPM_BUILD_DIR  CMake build tree location (default: <repo>/build)
#   KORPM_BIN_DIR    where the executables go (default: <repo>/sbg/bin, the
#                    traditional location; set it to a scratch dir to keep the
#                    tracked sbg/bin directory untouched)
# Executables keep the traditional names (korpm_gcc/pdbtool_gcc/rmsd_gcc for
# GCC, korpm/pdb/rmsd for Intel).
set -e
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BUILD="${KORPM_BUILD_DIR:-$ROOT/build}"
EXTRA=()
BINDIR="$ROOT/sbg/bin"
if [ -n "${KORPM_BIN_DIR:-}" ]; then
  EXTRA+=(-DKORPM_BIN_DIR="$KORPM_BIN_DIR")
  BINDIR="$KORPM_BIN_DIR"
fi
cmake -S "$ROOT" -B "$BUILD" "${EXTRA[@]}" "$@"
cmake --build "$BUILD" -j"$(nproc)"
echo "Done. Executables in $BINDIR"
