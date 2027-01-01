# Normalise the location-dependent fields of korpm output so that output
# hashes compare across runs and across clones.  Everything else passes through
# byte for byte, including every score, energy, RMSD and count column.
#
#   -v kind=raw     pass through (default) - all result files
#   -v kind=stdout  mask the filesystem locations the tools echo back
#
# korpm contains no time(), no srand()/rand() and no getpid() on any
# of the paths these cases exercise (verified by grep over sbg/src and by the
# two-run determinism check in README.md), so nothing numeric has to be masked
# and no clock stub is needed.  The only run-to-run variation is *where* the
# files live, which is metadata about the invocation, not program output:
#
#   readKORP> ... found in <abs path to korp6Dv1.bin> map.
#   readKORP> Reading raw meshes from <abs path to korp6Dv1.bin>
#   readKORP> Reading Bin-wise maps from ...        (same two, per map format)
#   For complete USAGE and HELP type: <abs path to the binary> --help
#
# The last one only appears when an argument fails to parse, but masking it
# costs nothing and keeps a broken run readable instead of path-noisy.
#
# Each mask is a literal string replacement (no regex, no & semantics) so a
# path containing regex metacharacters cannot corrupt the substitution.

function mask_literal(line, needle, repl,   out, i) {
    if (needle == "") return line
    out = ""
    while ((i = index(line, needle)) > 0) {
        out = out substr(line, 1, i - 1) repl
        line = substr(line, i + length(needle))
    }
    return out line
}

kind == "stdout" {
    line = $0
    line = mask_literal(line, score, "<score_file>")
    line = mask_literal(line, rama,  "<rama_file>")
    line = mask_literal(line, bin,   "<korpm_bin>")
    line = mask_literal(line, root,  "<repo>")
    print line
    next
}

{ print }
