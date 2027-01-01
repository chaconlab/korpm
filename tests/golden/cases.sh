# Case table for check.sh.  Sourced, not executed.
#
# Each entry of GOLDEN_CASES is  "name|tool|input|first_n|pdbdir|flags".
#   name    : identifier for --case
#   tool    : korpm
#   input   : repository-relative file copied into the run directory and passed
#             as the single unlabeled argument.  A leading "golden/" means the
#             file lives under tests/golden/cases/ instead of the repo root.
#   first_n : how many leading lines of that list to keep, or "all" for the
#             whole file.  Only meaningful for text lists; "all" copies PDBs
#             byte for byte.
#   pdbdir  : repository-relative directory passed to korpm as --dir (its PDBs
#             are read in place, never copied or written).  "-" for none.
#   flags   : arguments; the placeholders below are expanded by check.sh
#             @SCORE@   the KORP potential map   (--score_file)
#             @RAMA@    Dunbrack's neighbour PDFs (--rama_file)
#             @OUT@     output basename (-o)
#             @WEIGHTS@ the published 20-value KORPM weight vector
#   flags is word-split through `eval`, so quote any placeholder that expands to
#   several words (see readme3_weights) and keep shell metacharacters out of it.
#
# GOLDEN_EXTRA[name] is a whitespace-separated list of repository-relative
# paths copied beside the input (loop Multi-PDBs, decoy PDBs, ...).
#
# The cases are picked to reach different branches of korpm.cpp, not
# different amounts of the same work: the simple vs --dexp input parser, the
# --class/--rsa column layouts, the weighted (default -r 5) vs unweighted
# (-r 0) vs custom --weights paths, --single_chain, --binding, --frev, the
# comma-separated multi-mutation parser, the --opt partial-sum writer, and
# the Ramachandran run mode.

# Published KORPM weights (opt/README, "Kw=5 Kf=5" row of the k-fold table).
GOLDEN_WEIGHTS='1.906 0.777 0.839 0.916 2.362 0.936 1.124 2.533 0.992 2.703 1.687 1.205 1.152 0.992 1.634 1.406 1.194 2.432 1.501 2.564'

GOLDEN_CASES=(
  # ---- korpm -------------------------------------------------------------
  # README reference case: the three mutations of input.txt, the exact command
  # of README.md ("Usage").  A failure here is the published numbers breaking.
  "readme3|korpm|input.txt|all|Ssym|--score_file @SCORE@ -o @OUT@.txt"
  "readme3_unweighted|korpm|input.txt|all|Ssym|--score_file @SCORE@ -o @OUT@.txt -r 0"
  "readme3_single_chain|korpm|input.txt|all|Ssym|--score_file @SCORE@ -o @OUT@.txt --single_chain"
  "readme3_weights|korpm|input.txt|all|Ssym|--score_file @SCORE@ -o @OUT@.txt --weights '@WEIGHTS@'"
  "binding_single|korpm|input.txt|1|Ssym|--score_file @SCORE@ -o @OUT@.txt --binding"
  "multimut|korpm|golden/multimut.txt|all|Ssym|--score_file @SCORE@ -o @OUT@.txt"
  # --dexp: the Ssym benchmark format (pdb, mutation, experimental ddG, class,
  # rsa).  Twelve rows covers 1AMQ and 1BNI, i.e. two different PDB reloads.
  "ssym12_dexp|korpm|Ssym.txt|12|Ssym|--score_file @SCORE@ -o @OUT@.txt --dexp"
  "ssym12_class|korpm|Ssym.txt|12|Ssym|--score_file @SCORE@ -o @OUT@.txt --dexp --class"
  "ssym12_rsa|korpm|Ssym.txt|12|Ssym|--score_file @SCORE@ -o @OUT@.txt --dexp --rsa"
  # --frev rewrites each mutation backwards and prints a "Warning res" line per
  # case; it is the only path that re-synthesises mutstr inside the loop.
  "ssym12_frev|korpm|Ssym.txt|12|Ssym|--score_file @SCORE@ -o @OUT@.txt --dexp --frev"
  # --opt writes the 20x2 partial-sum columns korpm_opt consumes.  Input is the
  # real generated file from opt/, PDBs from Db/.
  "opt12_sums|korpm|opt/Id50c08_1merNCLB.in|12|Db|--score_file @SCORE@ -o @OUT@.txt --opt --dexp --class --rsa"
  # Larger real case: 40 consecutive S461 mutations over several proteins.
  "s461_40|korpm|S461.txt|40|S461|--score_file @SCORE@ -o @OUT@.txt --dexp"
  # Ramachandran run mode.  It needs 21 weights: without them korpm stops with an
  # error (until 2026-12-30 it read an unset pointer and died with SIGSEGV).
  "rama6_weights|korpm|input.txt|all|Ssym|--score_file @SCORE@ --rama_file @RAMA@ -r 6 --weights '@WEIGHTS@ 1.0' -o @OUT@.txt"
  "rama6_noweights|korpm|input.txt|all|Ssym|--score_file @SCORE@ --rama_file @RAMA@ -r 6 -o @OUT@.txt"
)

declare -A GOLDEN_EXTRA=()
