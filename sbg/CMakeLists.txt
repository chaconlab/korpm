# ---------------------------------------------------------------------------
# KORPM build (replaces the former Eclipse CDT managed-build makefiles).
# Included from the repository root CMakeLists.txt, which handles project(),
# KORPM_USE_ENV_FLAGS and KORPM_INTEL (they must run before project()).
#
# Options declared here:
#   KORPM_BUILD_TOOLS    ON  (default) = also build the pdb and rmsd utilities
#   KORPM_BUILD_OPT      OFF (default) = ON builds korpm_opt (needs NLopt)
#   KORPM_BIN_DIR        where executables go (default: <this dir>/bin, i.e.
#                        sbg/bin, the same place the old makefiles wrote them)
# ---------------------------------------------------------------------------
option(KORPM_BUILD_TOOLS "Build the pdb and rmsd utilities"                     ON)
option(KORPM_BUILD_OPT   "Build korpm_opt (requires NLopt)"                     OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Every optimisation/debug flag comes from the per-target lists below (taken
# from the old Eclipse makefiles). CMake's own Release flags (-O3 -DNDEBUG)
# would add -DNDEBUG, i.e. silently disable assert(): keep them empty.
set(CMAKE_CXX_FLAGS_RELEASE "")

# Output layout: static libraries in <build>/lib, executables in <sbg>/bin
# (the old makefiles wrote the archives to sbg/lib; they are kept in the build
# tree instead so the source tree stays clean — nothing outside CMake consumes
# them, the executables link the targets directly).
set(KORPM_BIN_DIR "${CMAKE_CURRENT_SOURCE_DIR}/bin" CACHE PATH "Directory for the executables")
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/lib")
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${KORPM_BIN_DIR}")

# Sources include their headers as <libpdb/include/...>, <tclap/...>, <cmdl/...>
# relative to src/ (the old makefiles used -I../../../src); the sbg/includes/
# symlink dir is NOT needed (several of its symlinks are dangling).
set(KORPM_SRC "${CMAKE_CURRENT_SOURCE_DIR}/src")

# Old naming scheme: the GCC products carried a _gcc suffix, the Intel ones did not.
if(KORPM_INTEL)
  set(_toolchain intel)
  # Lab decision: icpx and -qmkl everywhere (the old makefiles only passed
  # -qmkl=parallel to the korpm compile/link; adding it to the libraries is
  # inert because they make no MKL calls).
  set(KORPM_COMMON_COMPILE -qmkl=parallel)
  set(KORPM_COMMON_LINK    -qmkl=parallel)
else()
  set(_toolchain gcc)
  set(KORPM_COMMON_COMPILE)
  set(KORPM_COMMON_LINK)
endif()
message(STATUS "KORPM: toolchain=${_toolchain} compiler=${CMAKE_CXX_COMPILER} build type=${CMAKE_BUILD_TYPE}")

# ---------------------------------------------------------------------------
# Helpers. Flags are per target and per toolchain, exactly as in the old
# <module>/Release_gcc and Release_intel subdir.mk/makefile files.
#
#   korpm_library(<target> DIR <src subdir> SOURCES <files...>
#                 OUT_GCC <name> OUT_INTEL <name>
#                 [INCLUDE_SRC_ROOT] FLAGS_GCC <...> FLAGS_INTEL <...>)
#   korpm_executable(<target> DIR <src subdir> SOURCES <files...>
#                 OUT_GCC <name> OUT_INTEL <name> [LIBS <targets...>]
#                 FLAGS_GCC <...> FLAGS_INTEL <...> LINK_INTEL <...>)
# ---------------------------------------------------------------------------
function(korpm_library target)
  cmake_parse_arguments(A "INCLUDE_SRC_ROOT" "DIR;OUT_GCC;OUT_INTEL"
                          "SOURCES;FLAGS_GCC;FLAGS_INTEL" ${ARGN})
  set(srcs)
  foreach(f ${A_SOURCES})
    list(APPEND srcs "${KORPM_SRC}/${A_DIR}/${f}")
  endforeach()
  add_library(${target} STATIC ${srcs})
  target_include_directories(${target} PRIVATE "${KORPM_SRC}/${A_DIR}/include")
  if(A_INCLUDE_SRC_ROOT)
    target_include_directories(${target} PRIVATE "${KORPM_SRC}")
  endif()
  if(KORPM_INTEL)
    target_compile_options(${target} PRIVATE ${A_FLAGS_INTEL} ${KORPM_COMMON_COMPILE})
    set_target_properties(${target} PROPERTIES OUTPUT_NAME ${A_OUT_INTEL})
  else()
    target_compile_options(${target} PRIVATE ${A_FLAGS_GCC})
    set_target_properties(${target} PROPERTIES OUTPUT_NAME ${A_OUT_GCC})
  endif()
endfunction()

function(korpm_executable target)
  cmake_parse_arguments(A "" "DIR;OUT_GCC;OUT_INTEL"
                          "SOURCES;LIBS;FLAGS_GCC;FLAGS_INTEL;LINK_INTEL" ${ARGN})
  set(srcs)
  foreach(f ${A_SOURCES})
    list(APPEND srcs "${KORPM_SRC}/${A_DIR}/${f}")
  endforeach()
  add_executable(${target} ${srcs})
  target_include_directories(${target} PRIVATE "${KORPM_SRC}")
  if(A_LIBS)
    target_link_libraries(${target} PRIVATE ${A_LIBS})
  endif()
  if(KORPM_INTEL)
    target_compile_options(${target} PRIVATE ${A_FLAGS_INTEL} ${KORPM_COMMON_COMPILE})
    target_link_options(${target} PRIVATE ${A_LINK_INTEL} ${KORPM_COMMON_LINK})
    set_target_properties(${target} PROPERTIES OUTPUT_NAME ${A_OUT_INTEL})
  else()
    target_compile_options(${target} PRIVATE ${A_FLAGS_GCC})
    set_target_properties(${target} PROPERTIES OUTPUT_NAME ${A_OUT_GCC})
  endif()
  # No install() rules: the old Eclipse build had no install step either.
endfunction()

# ---------------------------------------------------------------------------
# Libraries (old: libtools, libpdb/Release2_*, libenergy)
#
# Not built: libpdb/Release_* (libpdb.a / libpdb_gcc.a, -DVOLUME_INCLUDED).
# It needs libvolume, which is not part of this repository (the headers are
# included as <libvolume/include/...>), so the old makefile could not build it
# either (verified: `make all` in that directory fails with
# "libvolume/include/vlvolume.h: No such file or directory"), and no executable
# linked it (they all use libpdb2).
# ---------------------------------------------------------------------------
korpm_library(tools
  DIR libtools
  SOURCES Io.cpp Memstuff.cpp Surface.cpp
  OUT_GCC tools_gcc OUT_INTEL tools
  FLAGS_GCC   -O2 -U_FORTIFY_SOURCE -Wall -fmessage-length=0 -fno-omit-frame-pointer
  FLAGS_INTEL -O3 -inline-level=2)

korpm_library(pdb2
  DIR libpdb
  SOURCES Atomo.cpp Chain.cpp Condition.cpp Fragment.cpp MacroAccess.cpp MacroConst.cpp
          MacroInfo.cpp MacroModif.cpp MacroOI.cpp MacroS.cpp MacroV.cpp Molecule.cpp
          NAcid.cpp Nucleotide.cpp Protein.cpp ResIni.cpp Rotamer.cpp SMol.cpp Segment.cpp
          atomoperator.cpp container.cpp pdbIter.cpp residue.cpp
  INCLUDE_SRC_ROOT
  OUT_GCC pdb2_gcc OUT_INTEL pdb2
  FLAGS_GCC   -O2 -U_FORTIFY_SOURCE -g -Wall -fmessage-length=0 -fpermissive
              -Wno-maybe-uninitialized -Wno-unused-but-set-variable
  FLAGS_INTEL -g -O3 -inline-level=2)

korpm_library(energy
  DIR libenergy
  SOURCES icosa.cpp korpe.cpp pd2.cpp rama.cpp tobi.cpp
  INCLUDE_SRC_ROOT
  OUT_GCC energy_gcc OUT_INTEL energy
  FLAGS_GCC   -O3 -Wall -fmessage-length=0 -fpermissive
  FLAGS_INTEL -g -O3 -inline-level=2)

# ---------------------------------------------------------------------------
# Executables
# ---------------------------------------------------------------------------
korpm_executable(korpm
  DIR korpm
  SOURCES korpm.cpp
  LIBS energy pdb2 tools
  OUT_GCC korpm_gcc OUT_INTEL korpm
  FLAGS_GCC   -O3 -U_FORTIFY_SOURCE -g -Wall -fmessage-length=0 -fpermissive
  FLAGS_INTEL -g -O3 -no-multibyte-chars -fargument-noalias
  LINK_INTEL  -O3 -no-ipo)

if(KORPM_BUILD_TOOLS)
  korpm_executable(pdbtool
    DIR pdb
    SOURCES pdb.cpp
    LIBS pdb2 tools
    OUT_GCC pdbtool_gcc OUT_INTEL pdb
    FLAGS_GCC   -O2 -g -Wall -fmessage-length=0
    FLAGS_INTEL -O3 -inline-level=2
    LINK_INTEL  -O3)

  korpm_executable(rmsd
    DIR rmsd
    SOURCES rmsd.cpp
    LIBS pdb2 tools
    OUT_GCC rmsd_gcc OUT_INTEL rmsd
    FLAGS_GCC   -O3 -U_FORTIFY_SOURCE -g -Wall -fmessage-length=0 -fpermissive
    FLAGS_INTEL -g -O3 -inline-level=2
    LINK_INTEL  -O3)
endif()

# ---------------------------------------------------------------------------
# korpm_opt (optional). Only an Intel Eclipse configuration existed for it
# (-g -O3, -I src, -lnlopt) and compile_korpm.sh never built it, so it is off
# by default; the GCC flags below are therefore new, not taken from the old
# build. It is self-contained apart from NLopt.
# ---------------------------------------------------------------------------
if(KORPM_BUILD_OPT)
  find_library(KORPM_NLOPT_LIBRARY nlopt)
  find_path(KORPM_NLOPT_INCLUDE_DIR nlopt.hpp)
  if(NOT KORPM_NLOPT_LIBRARY)
    message(FATAL_ERROR "KORPM_BUILD_OPT=ON needs the NLopt library (libnlopt) and it was not "
                        "found. Install it, e.g. 'sudo apt install libnlopt-cxx-dev' or "
                        "'conda install -c conda-forge nlopt', or point CMake to it with "
                        "-DCMAKE_PREFIX_PATH=<nlopt prefix> or -DKORPM_NLOPT_LIBRARY=<path/to/libnlopt>.")
  endif()
  if(NOT KORPM_NLOPT_INCLUDE_DIR)
    # nlopt.h/nlopt.hpp are also vendored in includes/opt.
    set(KORPM_NLOPT_INCLUDE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/includes/opt")
    message(STATUS "KORPM: nlopt.hpp not found on the system, using the copy in includes/opt")
  endif()
  message(STATUS "KORPM: using NLopt ${KORPM_NLOPT_LIBRARY} (headers: ${KORPM_NLOPT_INCLUDE_DIR})")

  korpm_executable(korpm_opt
    DIR korpm_opt
    SOURCES korpm_opt.cpp
    OUT_GCC korpm_opt_gcc OUT_INTEL korpm_opt
    FLAGS_GCC   -O3 -g
    FLAGS_INTEL -g -O3
    LINK_INTEL  -O3)
  target_include_directories(korpm_opt PRIVATE "${KORPM_SRC}" "${KORPM_NLOPT_INCLUDE_DIR}")
  target_link_libraries(korpm_opt PRIVATE "${KORPM_NLOPT_LIBRARY}")
endif()
