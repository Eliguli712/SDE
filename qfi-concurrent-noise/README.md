# Concurrent noise can strictly increase the quantum Fisher information

Paper, LaTeX source and replication code for *Concurrent noise can strictly increase the quantum Fisher
information of a fixed sensing protocol: an exactly solvable example* (Haocheng Han, 2026).

**Paper:** [`paper/qfi_concurrent_noise_hal.pdf`](paper/qfi_concurrent_noise_hal.pdf) (6 pages, A4).

A θ-independent channel applied after the parameter is encoded can never increase the quantum Fisher
information (QFI). The paper shows that this fails when the noise acts during the encoding and does not commute
with its generator. For a three-level system with H = θG and one incoherent jump L = √Γ |+⟩⟨g|, the master
equation is solved exactly, and for the same initial state, evolution time and optimal measurement

    F_Q(Γ) ≥ Γ² (Re K)² / (1 − e^{−Γt}) > 0 = F_Q(0)    for every θ ∈ ℝ, t > 0, Γ > 0.

The analytic core is machine-checked in Lean 4 / Mathlib, and every claim is checked against a direct numerical
solution of the master equation.

## Contents

| Path | What it is |
|---|---|
| `paper/` | the paper: PDF, self-contained LaTeX source, figures, files embedded in the PDF, fonts; see `paper/README.md` |
| `lean/` | Lean 4 / Mathlib proof of Lemma 2, Lemma 3 and the positivity chain of Theorem 1; three mutants Lean must reject; compiler logs; see `lean/README.md` |
| `numerics.py` | master-equation QFI vs closed form, Table 1; writes `results.json` |
| `figures.py` | Figures 1-3 (writes `figures/`) |
| `tests/test_lean_lemmas.py` | 36 numerical tests of the Lean lemmas |
| `verify_claims.py` | 28 claim-by-claim checks of the paper (Appendix F), 80-digit arithmetic where needed |
| `hal_compile_check.py` | replays the LaTeX compilation of the HAL archive (CCSD converter) on a source zip |
| `sde_connections.py` | 18 checks for the links to SDEs, inference and maximum entropy described in the [top-level README](../README.md) |
| `results.json`, `verify_output.txt`, `sde_connections_output.txt`, `tests/test_output.txt`, `lean/*_output.txt` | recorded outputs |

## Reproduce

Python 3 with NumPy, SciPy and Matplotlib; Lean 4.35.0 with Mathlib v4.35.0 (commit `56a0058`);
TeX Live 2023 or later with XeLaTeX for the paper.
Run every command from this folder (`qfi-concurrent-noise/`).

```sh
# numerics and figures
python3 numerics.py && python3 figures.py

# lemma-level tests (seconds); run inside tests/: the suite imports ../numerics.py
(cd tests && python3 test_lean_lemmas.py)

# claim-by-claim verification of every number in the paper (seconds)
python3 verify_claims.py

# SDE unravellings, Fisher information of the emission record, entropy, Kubo-Mori metric (about 20 s)
python3 sde_connections.py

# Lean (minutes with the Mathlib cache; about 45 min from source on 2 cores)
cd lean
lake exe cache get        # prebuilt Mathlib; skip this to build Mathlib from source
lake build                # success = no errors and no 'declaration uses sorry' warning
cd ..

# paper
(cd paper && latexmk -xelatex qfi_concurrent_noise_hal.tex)

# replay HAL's compilation of the paper sources
python3 -c "import shutil; shutil.make_archive('sources', 'zip', 'paper')"
python3 hal_compile_check.py sources.zip /tmp/halcheck
```

Recorded results: `verify_claims.py` 28/28 claims verified; `sde_connections.py` 18/18 checks passed; `tests/test_lean_lemmas.py` 36/36 passed;
`lake env lean QFINoise/Basic.lean` exit code 0, and `#print axioms` lists only `propext`,
`Classical.choice` and `Quot.sound`; all three mutants rejected; HAL compile replay passes every check
(`paper/hal_compile_check_output.txt`).
