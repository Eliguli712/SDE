# QFINoise: Lean 4 / Mathlib

The real-variable analytic core of the paper, with six definitions and 24 lemmas/theorems.
`QFINoise/Basic.lean` is unchanged from the upstream mathematical source.

- Lean: `leanprover/lean4:v4.35.0`.
- Mathlib: `v4.35.0`, exact commit `56a005855ea17e0b0958f73ec801ae140b0a1679`.
- All dependency commits are pinned in `lake-manifest.json`.

```sh
export PATH="$HOME/.elan/bin:$PATH"
lake exe cache get Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic Mathlib.Analysis.SpecialFunctions.ExpDeriv Mathlib.Analysis.Calculus.Deriv.MeanValue
bash check.sh
# Return to qfi-concurrent-noise/:
cd ..
../.venv/bin/python scripts/check_mutants.py
```

`check.sh` performs `lake build`, then rechecks `Basic.lean` with warnings treated as errors.
`lake build` can print migration advisories about the project's legacy import syntax.
`build_output.txt`, `lean_output.txt` and `mutation_output.txt` are current local records.
The three audited results depend only on `propext`, `Classical.choice` and `Quot.sound`.
The deliberately false variants in `mutants/` are excluded from the normal library build.

The Lindblad solution, the interval-integral identification and QFI as a supremum over quantum
measurements are outside the Lean formalisation. `cfi_strictly_positive` explicitly assumes
the scalar measurement and derivative identities supplied by the paper.
