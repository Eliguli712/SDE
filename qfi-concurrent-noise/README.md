# Concurrent noise and quantum Fisher information

Paper and reproducible code for *Concurrent noise can strictly increase the quantum Fisher
information of a fixed sensing protocol: an exactly solvable example* (Haocheng Han, 2026).

The A4 author manuscript uses 11pt text, one column and 24mm margins. It includes the complete
analytic argument, figures, Lean source and current verification records. The real-variable
analytic core is formalised; the Lindblad model and measurement interpretation are not an
end-to-end Lean formalisation.

- [Paper PDF](paper/qfi_concurrent_noise_hal.pdf)
- [LaTeX source](paper/qfi_concurrent_noise_hal.tex)
- [Local reproduction report](reproduction.json)
- [HAL and arXiv submission preparation](SUBMISSION.md)

## Reproduce locally

Tested with CPython 3.14.3, NumPy 2.4.4, SciPy 1.17.1 and Matplotlib 3.10.8 on macOS arm64.
Python dependencies are pinned, including transitive packages, in `requirements.lock.txt`.
Use Python 3.14 to reproduce that complete environment; other Python versions require compatible wheels.

From this directory:

```sh
python3 -m venv ../.venv
../.venv/bin/python -m pip install -r requirements.lock.txt
../.venv/bin/python scripts/reproduce.py
```

Install [Elan](https://github.com/leanprover/elan#installation) first if needed. TeX Live with
XeLaTeX, latexmk, and Poppler (`pdfinfo`, `pdffonts`, `pdftotext`) are required for document checks.
The repository pins Lean 4.35.0 and Mathlib v4.35.0, commit
`56a005855ea17e0b0958f73ec801ae140b0a1679`, with all transitive commits in
`lean/lake-manifest.json`. Lake installs the pinned toolchain automatically.

The reproduction script downloads only the four imported Mathlib modules and their dependency
closure. With a complete existing cache, use `--skip-cache`. For code verification without a
TeX installation, add `--skip-paper`. Every stage fails with a nonzero exit code on failure;
`reproduction.json` records the environment, commands, return codes, durations and source hashes.

## Run individual stages

```sh
../.venv/bin/python numerics.py
../.venv/bin/python tests/test_lean_lemmas.py
../.venv/bin/python sde_connections.py
(cd lean && bash check.sh)
../.venv/bin/python scripts/check_mutants.py
../.venv/bin/python verify_claims.py
../.venv/bin/python figures.py
../.venv/bin/python scripts/prepare_paper.py
(cd paper && latexmk -xelatex -halt-on-error qfi_concurrent_noise_hal.tex)
../.venv/bin/python scripts/package.py
../.venv/bin/python hal_compile_check.py dist/hal_sources.zip tmp/halcheck
```

The standalone source ZIP compiles after extraction, independently of this checkout. `dist/`
contains the PDF, HAL source ZIP, arXiv source ZIP, replication ZIP and SHA-256 manifest.
The local compatibility check does not contact HAL and cannot guarantee moderation acceptance.

## Verification scope

- `numerics.py`: 2,989-point master-equation / closed-form comparison and bound checks.
- `tests/test_lean_lemmas.py`: 36 finite-sample numerical and exact-rational diagnostics.
- `sde_connections.py`: 18 checks for quantum-jump/diffusive SDEs and information metrics.
- `verify_claims.py`: 28 checks of reported numbers, with 80-digit arithmetic where used.
- `lean/check.sh`: `lake build`, source recheck with warnings as errors, three axiom audits.
- `scripts/check_mutants.py`: three deliberate false variants must be rejected by Lean.

The root/sign statements concerning the slope function are observations on a finite grid,
not certified uniqueness results on a continuous interval. Compiler records are regenerated
locally; historical Linux outputs are not used as evidence for the current build.

## Files

`lean/` holds the formalisation and dependency lock; `paper/` is a standalone source tree;
`scripts/` implements reproduction, record refresh and packaging. Numerical JSON and plain-text
records are kept with their generating scripts. Local environments, dependency caches and TeX
intermediates are excluded from Git and from the replication package.
