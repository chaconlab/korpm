cmake_minimum_required(VERSION 3.16)

# ---------------------------------------------------------------------------
# KORPM (korpm, korpm_opt) — thin root entry point. The build itself (targets, per-module flags
# taken from the former Eclipse CDT makefiles) lives in sbg/CMakeLists.txt.
#
#   cmake -S . -B build                          && cmake --build build -j
#   cmake -S . -B build-intel -DKORPM_INTEL=ON   && cmake --build build-intel -j
#
# The options handled here must precede project() (they influence compiler
# detection and the flags it inherits from the environment):
#   KORPM_USE_ENV_FLAGS  OFF (default) = ignore CXXFLAGS/CFLAGS/CPPFLAGS/
#                        LDFLAGS inherited from the shell (an active conda
#                        environment exports -march=..., -rpath ...; the old
#                        Eclipse makefiles ignored them).
#   KORPM_INTEL          OFF (default) = compiler found by CMake (g++, ...),
#                        ON = Intel oneAPI icpx (+ -qmkl).
# The remaining options (KORPM_BUILD_TOOLS, KORPM_BUILD_OPT, KORPM_BIN_DIR)
# are declared in sbg/CMakeLists.txt.
#
# There is deliberately no KORPM_MPI option: the old Eclipse project had no
# MPI configuration (only Release_gcc/Release_intel, plus Release2_* for
# libpdb and Release_intel for korpm_opt) and the code contains no MPI.
# ---------------------------------------------------------------------------
option(KORPM_USE_ENV_FLAGS "Honour CXXFLAGS/CFLAGS/CPPFLAGS/LDFLAGS from the environment" OFF)
if(NOT KORPM_USE_ENV_FLAGS)
  foreach(_v CXXFLAGS CFLAGS CPPFLAGS LDFLAGS)
    unset(ENV{${_v}})
  endforeach()
endif()

option(KORPM_INTEL "Build with the Intel compiler (icpx) and MKL (-qmkl)" OFF)
if(KORPM_INTEL AND NOT CMAKE_CXX_COMPILER)
  find_program(KORPM_ICPX icpx)
  if(NOT KORPM_ICPX)
    message(FATAL_ERROR "KORPM_INTEL=ON but 'icpx' was not found. Load the Intel oneAPI "
                        "environment first (e.g. 'source /opt/intel/oneapi/setvars.sh'), "
                        "or pass -DCMAKE_CXX_COMPILER=<path/to/icpx>.")
  endif()
  set(CMAKE_CXX_COMPILER ${KORPM_ICPX})
endif()

project(KORPM VERSION 1.0 LANGUAGES CXX)

# KORPM_WERROR=ON turns every compiler warning into an error, chaconlib included (it is
# fetched below, so it gets the flag too). The sources build without a warning under
# gcc 13 with the flags of this file; off by default so a newer compiler that adds a
# warning does not break the build. Verification builds should turn it on.
option(KORPM_WERROR "Treat compiler warnings as errors" OFF)
if(KORPM_WERROR)
  add_compile_options(-Werror)
endif()

# Guard the actual compiler, not just the selection above: KORPM_INTEL=ON with a
# pre-set -DCMAKE_CXX_COMPILER=<non-Intel> would otherwise configure fine and die
# later on Intel-only flags (-inline-level=2, -qmkl, ...).
if(KORPM_INTEL AND NOT CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
  message(FATAL_ERROR "KORPM_INTEL=ON requires the Intel oneAPI compiler icpx, but the C++ "
                      "compiler is ${CMAKE_CXX_COMPILER} (${CMAKE_CXX_COMPILER_ID}). Load the "
                      "oneAPI environment (e.g. 'source /opt/intel/oneapi/setvars.sh') and "
                      "configure without -DCMAKE_CXX_COMPILER, or with "
                      "-DCMAKE_CXX_COMPILER=<path/to/icpx>.")
endif()
# icpx defaults to -fp-model=fast, which reorders floating-point arithmetic and
# changes results; precise keeps the IEEE semantics the gcc build has.
if(KORPM_INTEL)
  add_compile_options(-fp-model=precise)
endif()

add_subdirectory(sbg)
