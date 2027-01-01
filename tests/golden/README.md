# Golden output check

Byte-level equivalence gate for refactoring. It runs a fixed set of KORPM (mutation ΔΔG)
cases with the tracked binary and hashes every file each run
produces, so a refactor step that silently changes the scoring or the output format shows up as a
hash difference instead of a drift in published numbers.

```bash
tests/golden/check.sh                        # compare against reference/hashes.txt
```

Exit status is 0 only when every hash matches. Nothing is compiled: the harness runs the tracked
`sbg/bin/korpm_gcc` as it is checked in. All work happens under
`$TMPDIR`; the repository is only ever read.

## Options

| flag | meaning |
|---|---|
| `-b, --bin PATH` | korpm binary to check (default `sbg/bin/korpm_gcc`) |
| `--score_file PATH` | KORP potential map (default `pot/korp6Dv1.bin`) |
| `--rama_file PATH` | Dunbrack PDFs (default `pot/dunbrack.bin`) |
| `--case NAME` | run only this case, repeatable (names from `--list`) |
| `--list` | print the case table and exit |
| `--update` | rewrite `reference/hashes.txt` from the current binaries |
| `-o, --out DIR` | scratch directory (default under `$TMPDIR`) |
| `--keep` | keep the run directories and print the path, for diffing failures by hand |

`--case` compares only the cases that ran, so one case is a quick check of one branch. `--update`
refuses a subset, which would write a partial reference. A full run takes about 19 s.

A failing run prints the hash diff; `--keep` plus the case name is then enough to diff the files:

```bash
tests/golden/check.sh --case readme3 --keep
diff -u <kept-dir>/readme3/out.txt <expected>/out.txt
```

## Determinism: no clock stub is needed

rcd needs `faketime.c` because it seeds from `time(0) + pid`. korpm does not. Grepping the sources
the executables are built from (`sbg/src/korpm/korpm.cpp`,
chaconlib's `src/libenergy/*.cpp`, `src/libpdb/*.cpp`, `src/libtools/*.cpp`) finds no `srand`, no
`rand()`, no `getpid()`, and no `time()` call on any path these cases take. `libtools/include/Mersenne.h`
is a header-only Mersenne Twister that nothing instantiates, and `libtools/include/real_timer.h` (Santy's timer) is
included but never started in `korpm.cpp`. Every output file
these cases produce is timing-free, which the repeated runs below confirm.

Three consecutive full runs produced byte-identical hash sets (same lines, same order-independent
sort), and all three matched the committed reference. No numeric column is masked anywhere.

## What is normalised

Only filesystem locations, never a number. `normalize.awk` masks them and passes every other byte
through:

| file | field | mask |
|---|---|---|
| `_stdout` | the absolute path of the KORP map, echoed twice by `readKORP>` | `<score_file>` |
| `_stdout` | the absolute path of the Dunbrack file | `<rama_file>` |
| `_stdout` | the absolute path of the binary, on the tclap `For complete USAGE and HELP type:` line (only printed when an argument fails to parse) | `<korpm_bin>` |
| `_stdout` | any remaining repository-root prefix | `<repo>` |

Without the first mask every run failed on all `_stdout` files, because `readKORP>` prints the
`--score_file` argument verbatim and that argument is wherever the clone happens to live. Each mask
is a literal string replacement, not a regex, so a path with metacharacters cannot corrupt it.

Result files (`out.txt`, `out_score.txt`) are hashed completely unnormalised.

## Cases

`cases.sh` holds the table; `--list` prints it. 13 cases, 26 hashed artifacts (one `_stdout` plus
one result file per case). Inputs are all real data already in the repository.

| case | covers |
|---|---|
| `readme3` | the exact `README.md` "Usage" command: `input.txt`, three mutations, default `-r 5` weighted path |
| `readme3_unweighted` | `-r 0`, the unweighted branch (it emits `0.000` for every row; that is the current behaviour and is pinned as such) |
| `readme3_single_chain` | `--single_chain`, chain selection from the mutation code |
| `readme3_weights` | `--weights` with the published 20-value vector from `opt/README` (`Kw=5 Kf=5`) |
| `binding_single` | `--binding`, ddG = ddGab − ddGa on a one-mutation list |
| `multimut` | the comma-separated `list_mutstr` parser; two real 1BNI Ssym mutations combined into one line (no shipped file uses that syntax) |
| `ssym12_dexp` | `--dexp`, the Ssym five-column input format, 12 rows over two PDB reloads |
| `ssym12_class` | `--class`, homology-class column layout |
| `ssym12_rsa` | `--rsa`, relative-surface-area column layout |
| `ssym12_frev` | `--frev`, reverse-mutation synthesis and its `Warning res` lines |
| `opt12_sums` | `--opt --dexp --class --rsa` on the real `opt/Id50c08_1merNCLB.in` against `Db/`; the 20×2 partial-sum columns `korpm_opt` consumes |
| `s461_40` | larger real case: 40 consecutive `S461.txt` mutations against `S461/` |
| `rama6_weights` | `-r 6 --rama_file` (Ramachandran run mode) with 21 weights; the last one, the Ramachandran coefficient, is 1.0. It pins the code path, the value is not a fitted one |
| `rama6_noweights` | the same without `--weights`: korpm stops with an error, exit code 1. Until 2026-12-30 it died with SIGSEGV (case `rama6_crash`) |

The six `korpe` cases (12 hashes) that this suite also held until 2026-12-22 moved to the Korp
repository with the program. The remaining hashes are the ones recorded on 2026-12-14.

## Toolchain note

The reference is recorded from the GCC builds. The unsuffixed `sbg/bin/korpm`
is the old Intel oneAPI product and cannot run here at all:

```
sbg/bin/korpm: error while loading shared libraries: libimf.so: cannot open shared object file
```

Pass `-b sbg/bin/korpm` only inside a sourced oneAPI shell; outside it the
harness reports a dynamic-linker failure on every case, which is a missing runtime, not a numerical
difference.

## Verification performed when this reference was recorded

* **Determinism.** Three full runs, same hashes, all equal to the reference.
* **Fresh copy.** The repository tar-copied to `/tmp` (different absolute root) and run there: PASS.
  This is what the `<repo>` and `<score_file>` masks buy.
* **Negative control, input list.** First row of `S461.txt` changed `SA11A` → `SA11G` in a scratch
  copy: exit 1, exactly the two `s461_40` lines differ.
* **Negative control, structure.** `CA` x-coordinate of `ALA A74` in `Ssym/1BNI.pdb` shifted +2.0 Å:
  exit 1, every 1BNI case differs (`readme3`, `readme3_single_chain`, `readme3_weights`, `multimut`,
  all four `ssym12_*`) and nothing else.
* **Negative control, binary output.** A stand-in `-b` that runs the real binary and then changes one
  score from `-1.396` to `-1.397`: exit 1, one `readme3 out.txt` line differs. This is the shape of
  failure a refactor regression produces.

## Limits

* **Sensitivity is the tool's own.** A perturbation smaller than the potential's binning leaves the
  output untouched: +0.01 Å and +0.05 Å on a single `CA` produced no hash change at all, because the
  6D map bins distances into 36 cells over a 16 Å cutoff and the scores are printed to three
  decimals. That is not a harness gap — a refactor that changed the last printed digit *is* caught
  (see the binary control above) — but a negative control must move a coordinate by ~1 Å or change a
  mutation to be visible.
* `korpm_opt` (the NLopt front-end, `KORPM_BUILD_OPT=ON`, off by default) is not covered.
* `pdbtool` and `rmsd` are not covered.
* Run mode 56 (KORP and Ramachandran together) is not covered.
* Hashes are tied to the exact flags in `CMakeLists.txt`. A rebuild with the same flags is expected
  to reproduce them; changing the optimisation level has not been checked.
* `pot/korp6Dv1.bin` and `pot/dunbrack.bin` are git-LFS objects. `git lfs pull` before running, or
  the harness stops with `missing KORP map`.

## Regenerating the reference

Only after a change that is *supposed* to alter output, and with the diff read first:

```bash
tests/golden/check.sh --update
tests/golden/check.sh            # confirm it is reproducible, not just self-consistent
```

`--update` is self-consistent by construction, so only a fresh `check.sh` proves the new hashes
reproduce.
