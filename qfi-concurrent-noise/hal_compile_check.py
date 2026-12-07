"""Local LaTeX source-package compatibility check for a HAL deposit.

Uses a locally modelled CCSD converter recipe; it does not contact HAL, prove
compatibility with its current server, or guarantee acceptance by moderation.

Usage: python3 hal_compile_check.py <sources.zip> <empty working directory>
Exit code 0 means the local checks passed and an independent PDF was produced.
"""
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

src_zip, requested_work = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
requested_work.mkdir(parents=True, exist_ok=True)
work = Path(tempfile.mkdtemp(prefix="run-", dir=requested_work))
shutil.copy2(src_zip, work / src_zip.name)


def say(ok, msg):
    print(("PASS " if ok else "FAIL ") + msg)
    if not ok:
        sys.exit(1)


# recurseUnzip(): extract every .zip in place, delete it, repeat until none is left
while True:
    zips = [p for p in work.rglob("*") if p.is_file() and p.suffix.lower() == ".zip"]
    if not zips:
        break
    for z in zips:
        with zipfile.ZipFile(z) as zf:
            for item in zf.infolist():
                target = (z.parent / item.filename).resolve()
                if not target.is_relative_to(work):
                    raise ValueError(f"Unsafe archive member: {item.filename}")
            zf.extractall(z.parent)
        z.unlink()
print("unzip: done (inner .zip files extracted and deleted, as HAL does)")

# mainTexFile(): .tex files containing \begin{document} (or \bye, \end, \documentstyle) at line start
main_re = re.compile(r"^\s*(\\begin\s*{document}|\\bye\s*$|\\end\s*$|\\documentstyle)")
tex_files = [p for p in work.rglob("*") if p.is_file() and p.suffix.lower() == ".tex"]
mains = [p for p in tex_files if any(main_re.search(l) for l in p.read_text(errors="replace").splitlines() if l)]
if len(tex_files) == 1 and not mains:
    mains = tex_files
say(len(mains) == 1, f"main file detection: {[p.name for p in mains]} ({len(tex_files)} .tex file(s) in upload)")
main = mains[0]

# checkTexBin() / checkTexBinForFile(): first rule that matches, line by line; first file with a match wins
rules = [
    (re.compile(r"%% +-\*- +latex-command: *(pdflatex|latex|xelatex|tex) *-\*-"), None),
    (re.compile(r"^[^%]*\\(includegraphics|includepdf|epsfig)[^%]*\.(pdf|png|gif|jpg)\s*}", re.I), "pdflatex"),
    (re.compile(r"^[^%]*\\pdfoutput\s*=\s*1"), "pdflatex"),        # only within the first 10 lines
    (re.compile(r"usepackage.*(pdftex|hyperref)"), "pdflatex"),
    (re.compile(r"^[^%]*(\\bye|\\end)\s*$"), "tex"),
    (re.compile(r"^[^%]*\\usepackage{xltxtra}\s*$"), "xelatex"),
]
engine = "latex"
for f in sorted(p for p in work.rglob("*") if p.is_file() and re.search(r"\.(tex|pdf_t|tex_t)$", p.name, re.I)):
    found = ""
    for il, line in enumerate(l for l in f.read_text(errors="replace").splitlines() if l):
        for k, (rx, cmd) in enumerate(rules):
            if k == 2 and il >= 10:
                continue
            m = rx.search(line)
            if m:
                found = m.group(1) if cmd is None else cmd
                break
        if found:
            break
    if found:
        engine = found
        break
say(engine == "xelatex", f"engine selected by HAL's rules: {engine}")

# compile(): HAL runs "cd <upload root>; xelatex -interaction=nonstopmode <name>" with the bare file name,
# so the main file has to sit at the top level of the upload
say(main.parent == work, f"main file is at the top level of the upload ({main.relative_to(work)})")
stem = main.stem
cwd = work


def run():
    result = subprocess.run([engine, "-interaction=nonstopmode", "-halt-on-error", stem],
                            cwd=cwd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    if result.returncode:
        print((cwd / f"{stem}.log").read_text(errors="replace")[-4000:])
        say(False, "XeLaTeX returned a nonzero exit status")
    return (cwd / f"{stem}.log").read_text(errors="replace")


for ext in ("dvi", "pdf", "ps", "log", "toc", "idx", "aux", "auk", "blg", "ilg", "lof", "lot", "dep", "out"):
    (cwd / f"{stem}.{ext}").unlink(missing_ok=True)       # unlinkTexTmp()
log = run()
bad = []
for line in log.splitlines():
    m = re.match(r"^No file (.*)\.", line) or re.search(r"File (.*) not found\.", line)
    if m and not re.search(r"[\"`']?" + re.escape(stem) + r"[\'`\"]?\.(aux|bbl|ind|toc|brf|lof|lot|loe)", m.group(1)):
        bad.append(m.group(1))
say(not bad, f"first run: no missing input files {bad if bad else ''}")
say((cwd / f"{stem}.pdf").exists() or (cwd / f"{stem}.dvi").exists(), "first run produced output")
err = re.search(r"Package pdftex.def Error: File|latex error|found error:|dvips error|emergency stop|Undefined control sequence", log)
say(err is None, "first run: no compilation error pattern" + (f" ({err.group(0)})" if err else ""))
say(not re.search(r"^! ", log, re.M), "first run: no TeX error lines at all (stricter than HAL)")
# maybeRunBibtex(): bibtex runs when no .bbl exists; its output is ignored unless a <name>.bib exists
if not (cwd / f"{stem}.bbl").exists():
    with (cwd / "bibtex.log").open("w") as output:
        subprocess.run(["bibtex", stem], stdout=output, stderr=subprocess.STDOUT, cwd=cwd)
    print("bibtex: run as HAL does (no .bbl); its errors are ignored by HAL because no .bib file exists")
runs = 1
log = run(); runs += 1                                  # second run (cross-references)
for _ in range(2):                                      # at most two more, only if LaTeX asks
    if re.search(r"Rerun to ", log):
        log = run(); runs += 1
say(not re.search(r"Warning: (Citation.*undefined|.*undefined citations)", log), "no undefined citations")
say(not re.search(r"Warning: Reference .* undefined", log), "no undefined references (stricter than HAL)")
say(not re.search(r"Rerun to ", log), f"references settled after {runs} runs (HAL allows up to 4)")
say(not re.search(r"^! ", log, re.M), "final run: no TeX error lines")
say(not re.search(r"^(Overfull|Underfull) \\hbox", log, re.M), "final run: no overfull/underfull boxes")
pdf = cwd / f"{stem}.pdf"
say(pdf.exists(), f"PDF produced: {pdf.name}")
info = subprocess.run(["pdfinfo", str(pdf)], capture_output=True, text=True).stdout
pages = re.search(r"Pages:\s+(\d+)", info).group(1)
say(re.search(r"^Encrypted:\s+no$", info, re.M) is not None, "PDF not encrypted (HAL: no protected files)")
fonts = subprocess.run(["pdffonts", str(pdf)], capture_output=True, text=True).stdout.splitlines()[2:]
say(all(l.split()[-5] == "yes" for l in fonts if l.strip()), f"all {len(fonts)} fonts embedded")
print(f"pages: {pages}")
