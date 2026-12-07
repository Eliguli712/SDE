"""Build deterministic standalone source and replication ZIPs, excluding local environments."""
import hashlib
import os
from pathlib import Path
import zipfile

ROOT = Path(__file__).resolve().parents[1]
DIST = ROOT / "dist"
DIST.mkdir(exist_ok=True)

def write_zip(path, entries):
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for source, target in sorted(entries, key=lambda item: item[1]):
            info = zipfile.ZipInfo(target, date_time=(2026, 11, 28, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = (0o100644 << 16)
            archive.writestr(info, source.read_bytes())

paper = ROOT / "paper"
sources = [(paper / "qfi_concurrent_noise_hal.tex", "qfi_concurrent_noise_hal.tex"),
           (paper / "latexmkrc", "latexmkrc"), (paper / "README.md", "README.md")]
for directory in ("figures", "fonts", "records"):
    sources += [(p, p.relative_to(paper).as_posix()) for p in (paper / directory).rglob("*") if p.is_file()]
write_zip(DIST / "hal_sources.zip", sources)
write_zip(DIST / "arxiv_sources.zip", [item for item in sources if item[1] not in {"README.md", "latexmkrc"}])

replication = []
for directory, children, files in os.walk(ROOT):
    children[:] = [name for name in children if not name.startswith(".") and name not in {"__pycache__", "tmp", "dist"}]
    for name in files:
        p = Path(directory) / name
        if name.startswith(".") or p.suffix in {".aux", ".out", ".log", ".xdv", ".fls", ".fdb_latexmk", ".pyc"}:
            continue
        if name in {"cache_output.txt", "compile_output.txt", "python_install_output.txt"}:
            continue
        relative = p.relative_to(ROOT)
        replication.append((p, "qfi-concurrent-noise/" + relative.as_posix()))
write_zip(DIST / "replication.zip", replication)
pdf = paper / "qfi_concurrent_noise_hal.pdf"
(DIST / pdf.name).write_bytes(pdf.read_bytes())
artifacts = sorted(p for p in DIST.iterdir() if p.name != "SHA256SUMS.txt" and p.is_file())
(DIST / "SHA256SUMS.txt").write_text("".join(hashlib.sha256(p.read_bytes()).hexdigest() + "  " + p.name + "\n"
                                           for p in artifacts))
for p in artifacts:
    print(p.name, p.stat().st_size, "bytes")
