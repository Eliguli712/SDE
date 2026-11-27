# HAL edition (6 pages, A4): LaTeX source

`qfi_concurrent_noise_hal.tex` is one self-contained file: the full edition's `main.tex` with every generated input and
log inlined, layout changes, smaller type for annotations only, and the content additions listed in
`changes.txt` (completed proof of Proposition 1, a corrected sentence in Section 7(4), a corrected
test command, Appendix F, links to the public repository https://github.com/Eliguli712/SDE).

Build (TeX Live 2023 or later; XeLaTeX is required for the Unicode in the Lean listing):

    latexmk -xelatex qfi_concurrent_noise_hal.tex

HAL compiles uploaded sources itself. The first line, `%% -*- latex-command: xelatex -*-`, tells HAL's
compiler to use XeLaTeX; without it HAL would pick pdfLaTeX because the file loads hyperref.

| File | Contents |
|---|---|
| `qfi_concurrent_noise_hal.tex` | the document (the only `.tex` file: HAL compiles every `.tex` that contains `\begin{document}`) |
| `figures/` | numerical figures 1-3 and the two Lean dependency graphs |
| `attachments/` | files embedded in the PDF. The Lean project is stored as `qfinoise_lean.zip.bin` because HAL extracts and deletes every uploaded `.zip`; the PDF shows and saves it as `qfinoise_lean.zip` (same bytes, sha256 `77f4c9689a856854...`) |
| `fonts/` | DejaVu Sans Mono (code font) with its licence, loaded by file name |
| `changes.txt` | every edit relative to the full edition, by kind (content, smaller type, layout) |
| `source_diff.txt` | unified diff: flattened full-edition source vs this file |
| `latexmkrc` | XeLaTeX settings for local builds with latexmk |
