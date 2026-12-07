# A4 author manuscript for repository deposit

The main file is `qfi_concurrent_noise_hal.tex`. It uses 11pt type, a single column and 24mm
margins. HAL does not prescribe this particular article class or page count; this is a readable
author manuscript, with full text, author metadata, references and reproducibility appendices.

```sh
latexmk -xelatex -interaction=nonstopmode -halt-on-error qfi_concurrent_noise_hal.tex
```

The first-line XeLaTeX directive follows HAL's documented compiler-selection convention.
The font files are bundled, including their licence. Records are stored as text files so
this directory has only one main `.tex` file. No Python, Lean, external webpage, shell-escape
or embedded executable archive is needed to compile it.

To refresh the records after rerunning the code, run `scripts/prepare_paper.py` from the
parent directory. `scripts/package.py` creates a clean ZIP whose main `.tex` file is at its
root. Do not upload TeX temporary files or `.lake/`.

The package is checked locally by extraction into a new working directory and independent
XeLaTeX runs. This verifies local compilation, references, encryption and font embedding;
it does not constitute a remote HAL submission or moderation decision.
