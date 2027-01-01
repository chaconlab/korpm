# Refactor record: korpm

At the start of the refactor korpm was the whole `sbg` source tree in one repository: the
program it ships (`korpm`, plus the optional `korpm_opt` front-end), the energy scorer `korpe`,
the utilities `pdb` and `rmsd`, the shared libraries `libpdb`, `libtools` and `libenergy`, and
two copies of third-party code (`sbg/src/tclap`, `sbg/includes/opt`). Each module was built by
its own Eclipse CDT managed-build makefiles, one pair per compiler (`Release_gcc`,
`Release_intel`), and the libraries were this repository's private copies of code that several
chaconlab programs carried. It is now a repository with two programs of its own
(`sbg/src/korpm`, `sbg/src/korpm_opt`), one CMake build, and every shared library, the `pdb` and
`rmsd` utilities and the command-line parser fetched from
[chaconlib](https://github.com/chaconlab/chaconlib) at a pinned commit. `korpe` left for the
Korp repository on 2026-12-22; korpm and Korp are sibling applications on chaconlib and neither
imports the other.

## Baseline

| | |
|---|---|
| Original state | the "version 1.19" commit (2024-07-05), the last commit before the refactor; the repository opens on 2021-10-13 |
| Build before | Eclipse CDT managed-build makefiles per module: `sbg/src/<module>/Release_gcc/` and `Release_intel/` (`makefile`, `subdir.mk`, `objects.mk`, `sources.mk`), plus `Release2_*` for `libpdb` |
| Version now | `main`. On 2027-01-01 the history was squashed into a single commit, so the commits this record describes are no longer in git; they are identified below by date and content. |
| chaconlib pin | `b50a8ba` (`KORPM_CHACONLIB_TAG` in `sbg/CMakeLists.txt`, full hash `b50a8bac5407b0b7f906e366947ad6c8595aa363`) |

## What moved out

| What | Where | Why |
|---|---|---|
| `sbg/src/libpdb`, `sbg/src/libtools`, `sbg/src/libenergy` | chaconlib `src/libpdb`, `src/libtools`, `src/libenergy` | Shared with the other chaconlab programs; built here with korpm's historical flags (since 2026-12-21) |
| `sbg/src/tclap/` (vendored TCLAP) | deleted; the parser comes from chaconlib's `chacon::cli`, which downloads upstream TCLAP | One parser for every chaconlab program (2026-12-29) |
| `sbg/includes/opt/nlopt.h`, `sbg/includes/opt/nlopt.hpp` | deleted; `korpm_opt` links the system NLopt found by CMake | Vendored copy of a system library (2026-12-29) |
| `korpe` (`sbg/src/korpe/`), its binaries `sbg/bin/korpe{,_gcc}`, `rcd6/`, `sbg/README_korp.txt`, `sbg/compile_korp.sh` | Korp | Owner decision of 2026-12-22: korpm and Korp are siblings on chaconlib |
| `sbg/src/pdb/pdb.cpp` | chaconlib `apps/pdb` | Several repositories build the same `pdb` utility (2026-12-22) |
| `sbg/src/rmsd/rmsd.cpp` | chaconlib `apps/rmsd` | Same reason (2026-12-22) |
| `sbg/src/korpm/time.h` | chaconlib | The timer was duplicated across repositories (2026-12-22) |
| Eclipse project files: `.cproject`, `.project`, `.settings/`, every `Release_*` makefile and `.mk`, the Eclipse `.gitignore` placeholders | deleted | Replaced by CMake (2026-12-04) |

`libpdb`'s `Release_*` configuration (`-DVOLUME_INCLUDED`) was never migrated: it needs
`libvolume`, which is not in this repository, so the old makefile could not build it either and
no executable linked it. `sbg/src/libenergy/` still holds two data files that no target compiles
(`dunbrack.bin`, `loco.score`).

## Build system

The root `CMakeLists.txt` is a thin entry point. It handles the two options that must be read
before `project()` and then does `add_subdirectory(sbg)`, where the build itself lives.

- `KORPM_USE_ENV_FLAGS` (`OFF`): when off, `CXXFLAGS`, `CFLAGS`, `CPPFLAGS` and `LDFLAGS` are
  unset before `project()`. An active conda environment exports `-march=...` and `-rpath` there,
  and the old Eclipse makefiles ignored them, so honouring them by default would silently change
  the numbers. The unset has to precede `project()` because compiler detection reads
  `$ENV{CXXFLAGS}`.
- `KORPM_INTEL` (`OFF`): `icpx` is located with `find_program` and assigned to
  `CMAKE_CXX_COMPILER` before `project()`, which is where the compiler is frozen. After
  `project()` a second guard fails the configure unless `CMAKE_CXX_COMPILER_ID` is `IntelLLVM`,
  so `-DKORPM_INTEL=ON` combined with a pre-set `-DCMAKE_CXX_COMPILER=<g++>` cannot configure
  successfully and then apply Intel-only flags to a g++ build. The Intel flavor adds
  `-fp-model=precise`, because icpx defaults to `-fp-model=fast`, which reorders floating-point
  arithmetic and moves scores between map bins.
- `KORPM_BUILD_TOOLS` (`ON`): also build `pdbtool` and `rmsd` from chaconlib's `apps/`.
- `KORPM_BUILD_OPT` (`OFF`): also build `korpm_opt`, which needs NLopt. It is off because only an
  Intel Eclipse configuration ever existed for it and the old wrapper never built it.
- `KORPM_BIN_DIR` (default `sbg/bin`): where the executables are written. The default is the
  tracked directory, so a plain build overwrites `sbg/bin/korpm_gcc`; point it at a scratch
  directory for a verification build.
- There is deliberately no `KORPM_MPI`: the Eclipse project had no MPI configuration and the code
  contains no MPI.

`sbg/CMakeLists.txt` declares two helpers, `korpm_library` and `korpm_executable`, that take the
per-module flag lists verbatim from the old `subdir.mk` files and select the GCC or the Intel set
plus the output name. `CMAKE_CXX_FLAGS_RELEASE` is cleared so CMake's own `-O3 -DNDEBUG` is not
appended: `-DNDEBUG` would silently disable `assert()`. Static libraries go to `<build>/lib`
(not to the source tree, as the old makefiles did); executables go to `KORPM_BIN_DIR`. The old
naming is preserved: `_gcc` suffix with GCC, no suffix with icpx. There are no `install()` rules,
because the old build had no install step.

`sbg/compile_korpm.sh` is a wrapper around the same two commands. It forwards extra arguments to
`cmake` and reads `KORPM_BUILD_DIR` and `KORPM_BIN_DIR` from the environment.

## Code changes

Only what korpm's own history shows. The shared libraries' code changes are recorded in
chaconlib.

| Kind | Date | Detail |
|---|---|---|
| Commented-out code removed | 2026-12-29 | 155 lines out of `sbg/src/korpm/korpm.cpp`, 407 out of `sbg/src/korpm_opt/korpm_opt.cpp` |
| Unused variables removed | 2026-12-29 | `korpm.cpp` |
| Wording renamed | 2026-12-28 | Debug output file names and the comments around them in `korpm.cpp` |
| Test data relabelled | 2026-12-28 | The Rosetta score-table label `kk.pdb` became `pose.pdb` in 66 PDB files under `removed/O/` |
| Command-line parser | 2026-12-29 | `#include <cli/CmdLine.h>` and link `chacon::cli`; the vendored NLopt headers went in the same commit |
| Shared code compiled from chaconlib | 2026-12-21 and 2026-12-22 | Libraries, `pdb`, `rmsd` and the timer |
| Long functions split | 2026-12-14 and 2026-12-15 | Done to `korpe` while it still lived here; the helpers moved to Korp with the program |

No float/double twin pair was merged into a template in korpm's own sources, and no duplicated
helper in `korpm.cpp` was replaced by a shared header beyond the parser and the timer above.

## Behaviour changes

Every change below can alter an output. They are the crash and uninitialised-memory fixes the
owner accepted; nothing else was allowed to move a number.

| Date | Change | New reference |
|---|---|---|
| 2026-12-04 | One-byte overflow when storing 5-character atom names (`libpdb/include/ResIni.h`) | Shipped binaries rebuilt the same day; the file now lives in chaconlib |
| 2026-12-04 | One-byte overflow writing two-character element symbols (`libpdb/include/Atomo.h`) | Shipped binaries rebuilt the same day; now in chaconlib |
| 2026-12-30 | `-r 56` with default weights read `W6D[20]`, one past the 20-entry `W6DR` array (stack overflow). It now uses the Ramachandran weight `WramaR[20]`, and `-r 6`/`-r 56` reject a custom `--weights` list shorter than 21 instead of reading past the end | Golden case `rama6_crash` (exit 139) replaced by `rama6_noweights` (clean error, exit 1) and a new `rama6_weights` case, in the chaconlib review-fix pin update of 2026-12-30 |
| 2026-12-30 | Without `--weights`, the Ramachandran coefficient is taken from the RAMA-only default set `WramaR[20]` | Same reference |
| 2026-12-30 | `-r 40` indexes the weights up to `W[39]` but accepted a 20-value list and printed garbage. It now exits with an error below 40 values | Default weights (40 values) unchanged, no golden case affected |
| 2026-12-30 | The per-mutation arrays were sized `nmut` but filled and read for `i <= nmut`, so every single-mutation run wrote one element past the end. They are now sized `nmut + 1` | No golden case covers it; the only reference rewrite of the period (2026-12-30) leaves every hash but the two Ramachandran cases alone |
| 2026-12-30 | Intel flavor passes `-fp-model=precise` | Intel binaries rebuilt the same day; `tests/golden/check.sh -b sbg/bin/korpm` passes with the g++ hashes |
| 2026-12-28 | Bytes of 66 tracked PDB files under `removed/O/` changed (the score-table label) | No golden case reads those files |

The shipped binaries under `sbg/bin/` were rebuilt from the corrected sources several times over
the period: twice on 2026-12-04, three times on 2026-12-23 and four times on 2026-12-30. The last
rebuild is against the chaconlib code of `b50a8ba`.

## Bugs left in place

`ISSUES.md` records what was found and deliberately not fixed, because a fix would change what
the program does. The open item is the 6D `switch` in `korpm.cpp`, which has no `default:`:
`run_mode` comes straight from the command line with no constraint, so a value outside
{5, 6, 21, 40, 56, 99} falls through the whole switch and `delta`, `Pwt` and `Pmut` are reported
without ever having been set. It was neither checked nor changed. The other item, the
uninitialised or dangling `W6D[20]` read, is closed in the code by requiring 21 weights on
`-r 6` and `-r 56`, but the value of the 21st default coefficient is still undecided: it is a
scientific choice, and the golden cases use 1.0 only to exercise the path. The README's migration
notes also record that `rmsd -o <name>` with a name that has no file extension segfaults, which
predates the refactor and was left as it is.

## How the refactor was verified

See `VERIFICATION.md` and `tests/golden/README.md`; they hold the detail. In short: the source of
the "version 1.19" baseline does not build alone (it lacks `libvolume`), so the original is the binary
the authors shipped in `main`, `sbg/bin/korpm_gcc`. `tests/golden/check.sh` was run with `-b` for
each binary over 13 cases covering the README usage command, the unweighted and single-chain
branches, custom weights, `--binding`, multi-mutation lists, the four `--dexp` column layouts,
the `korpm_opt` partial sums, a 40-mutation `S461` run and the Ramachandran modes. All 33 output
hashes were identical, including the then-present `rama6_crash` case, which crashed with SIGSEGV
in both binaries. `tests/golden/reference/hashes.txt` now holds 28 hash lines over the same 13
cases. The harness is byte-level: only filesystem paths are normalised, never a number.

## Records elsewhere

- `chaconlib/REPO_DESIGN.md`: the repository layout, the placement rules and the pin table.
- `chaconlib/DIVERGENCES.md`: the verdict for every shared file whose copies had diverged.
- `ISSUES.md` (this repository): bugs found and left unfixed.
- `VERIFICATION.md` (this repository): the equivalence check against the original program.
- `tests/golden/README.md`: the case table, what is normalised, and the negative controls run
  when the reference was recorded.

## Fresh clone check (2026-12-30)

Checked on a machine that had never held this code: a login node of the Ladon cluster,
AlmaLinux 9.9, CMake 3.31.8, g++ 11.5.0. Cloned from the public remote after the last binary rebuild of 2026-12-30, then the
quick start as this README writes it, and then the quick-start example with the binary that build
produced. Configure was given `-DCMAKE_PREFIX_PATH=<prefix>` because the node ships no development
packages for FFTW3, LAPACK/BLAS, ARPACK or NLopt; that prefix came from conda-forge, and running
the programs needed its `lib` on `LD_LIBRARY_PATH`. Result: the default build exits 0 and produces 33 executables. `git lfs pull` is required before the example, and `git lfs` is not installed on that node by default; after it, `pot/korp6Dv1.bin` is the real 331777205-byte map and the quick-start command scores its three mutations (1BNI IA76A -1.396, 1EY0 TA44V 0.108, 1IHB FA82Q -0.727).
