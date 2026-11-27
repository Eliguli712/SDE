# QFINoise (Lean 4 / Mathlib)

Machine-checked analytic core of *Concurrent noise can strictly increase the quantum Fisher
information of a fixed sensing protocol* (H. Han, 2026).

| File | Contents |
|---|---|
| `QFINoise/Basic.lean` | definitions `R, R1, u, Y, Y1, E`; 24 lemmas/theorems; axiom audit |
| `lean_output.txt` | compiler output of the final file (exit code 0, no warnings) |
| `first_compile_errors.txt` | errors of the first compilation and how each was fixed |
| `mutants/*.lean`, `mutation_output.txt` | three deliberately wrong variants; Lean rejects all three |
| `check.sh` | compiles `Basic.lean` against an existing Mathlib checkout and writes `lean_output.txt` |

Toolchain: Lean 4.35.0, Mathlib v4.35.0 (commit `56a0058`).

```
lake exe cache get     # prebuilt Mathlib; skip this to build Mathlib from source
lake build             # success = no errors and no 'declaration uses sorry' warning
# or, with an existing Mathlib checkout:
MATHLIB=/path/to/mathlib4 ./check.sh
```

Main results: `R_pos` (Lemma 3, Re K > 0), `fisher_two_outcome` (Lemma 2),
`cfi_strictly_positive` (the positivity chain of Theorem 1). `#print axioms` reports only
`propext`, `Classical.choice`, `Quot.sound` for all three.
