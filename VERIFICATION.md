# Verification against the original programs

Checked on 2026-12-29 (rcd, FRODOCK and IMOD also on 2026-12-28). "Original" means the program built from the git main branch of this repository (or its shipped binary where the source cannot be built alone). The owner considers the refactor correct.

The source of git main ("version 1.19", 2024-07-05) lacks libvolume, so it does not build alone; the binary shipped in main (sbg/bin/korpm_gcc, built by the authors) was used as the original. tests/golden/check.sh with -b for each binary, 13 cases (readme3 variants, ssym12 variants, opt12_sums, s461_40, multimut, binding, frev, rama6): all 33 output hashes identical, including the pre-existing SIGSEGV of rama6_crash (exit 139 in both). HEAD built with CMake on chaconlib (conda imodfitbuild prefix). The owner considers the refactor correct.
