# korpm issues

Findings from a static survey on 2026-12-14. **Nothing in this file was confirmed by
execution** — no build was run and no binary was invoked while producing it. Every item
is read out of the source; severity is what the code implies, not what was observed.

Branch at time of survey: `merge-korp`, as of 2026-12-11.

---

## 1. `W6D[20]` is read through a pointer that is uninitialised or dangling

`sbg/src/korpm/korpm.cpp:1016-1017`, inside `case 6:` of the 6D switch.

```c
for(int i = 0; i < 3; i++) // screen residues
{
    Pwt  += W6D[20]*EramaWT[i];
    Pmut += W6D[20]*EramaMut[i];
}
```

This loop is unconditional within `case 6:` — no `if (weighted)` or `run_mode` guard
around it.

`W6D` is declared at line 58 as `double *W6D;` **inside `main`** (which starts at line
32), so it is an uninitialised automatic pointer, not a null-initialised file-scope one.
It is written in exactly five places: 233 (`malloc` inside the `-w` parse), 866 and 868
(`W6D = W6DR` / `W6DK`), 1034 (`W6D21`), 1054 (`W6DRSA`).

### Path A — `-r 6` with no `-w`

Nothing on this path ever assigns `W6D`. Line 1016 reads through an uninitialised wild
pointer at offset 20. Because it is not a null dereference it will not reliably even
crash cleanly.

### Path B — `-r 56` with no `-w`

`case 56:` (829) and `case 5:` (830) share one block. That block sets:

```c
double W6DR[20] = { ... };   // line 861, block-local
...
if(run_mode == 56) W6D = W6DR;   // line 866
```

and then deliberately falls through:

```c
if(run_mode != 56)
    break;                  // lines 900-901
```

into `case 6:` at line 911. The shared block closes at line 909, so `W6DR`'s lifetime
has ended by the time line 1016 executes. The read is therefore **both** a dangling
pointer **and** an out-of-bounds index: index 20 of a 20-element array, valid range
0..19.

### Why the defaults do not save you

`weighted = true` (line 67) and `custom_weights = false` (line 59) are the defaults, so
neither path requires the user to opt into anything unusual. `run_mode 56` is a
supported mode, not dead code — it is handled at lines 185, 312, 654 and 683.

The 21-slot convention is real elsewhere: `W6D21[21]` at 1031 and `WramaR[21]` at 915.
The 20-element default arrays simply never received the extra slot.

### Checked and cleared

- `Wrama[...]` is indexed only inside the commented-out `/* */` "Weight correction"
  block at 1004-1013. The `WramaK[20]` (917) versus `WramaR[21]` (915) asymmetry is
  **not** a live out-of-bounds access.
- `EramaWT` / `EramaMut` are `float[3]` (787-788) and the loop bound is 3, so those
  indices are fine.

### Shape of a fix

Hoist the weight array out of the `case 56/5` block so its lifetime spans the
fallthrough, and give it 21 slots on every path rather than only on `case 21`. Whether
the 21st coefficient should be `0.0` or a fitted value is a science decision — a `0.0`
fill makes the term vanish, which is safe but is not the same model as the fitted
`W6D21`/`WramaR` vectors.

---

## 2. The 6D `switch` has no `default:`

`sbg/src/korpm/korpm.cpp:827` dispatches on `run_mode` with cases 56, 5, 6, 21, 40, 99
and no `default:`. The `default:` at line 814 belongs to the *3D* switch at line 795.

`run_mode` comes straight from the CLI with no `ValuesConstraint`, so any value outside
that set falls through the entire switch and `delta`, `Pwt` and `Pmut` are reported
without ever having been set. The help text lists three modes; the switch implements
six.

---

## Verification status

The de-facto golden harness is the command set in `README.md:125-155` against the
`Ssym` corpus, checking forward/reverse delta-delta-G anti-symmetry against the
published slope of -0.8207 (r = -0.8745). There are no unit tests and no CI.

Note that `--dump_sums` forces `weighted = false` (line 176), so the per-term dump path
and the weighted scoring path are different code paths: a `--dump_sums` capture will not
reproduce a weighted score and cannot be used to check this issue.

---

## Status 2026-12-30

Item 1 is closed in the code, not by choosing a default. `-r 6` and `-r 56` now stop with
an error when `--weights` gives fewer than 21 values, and mode 99 when it gives fewer than
20, so `W6D[20]` is never read unset. The default value of the 21st weight (the
Ramachandran coefficient) is still undecided: it is a scientific choice, and the golden
cases `rama6_noweights` and `rama6_weights` use 1.0 only to exercise the code.

Item 2 (no `default:` in the 6D `switch`) was not checked or changed.
