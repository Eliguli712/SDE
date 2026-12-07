"""Run the complete local reproduction, failing immediately on an unsuccessful stage."""
import argparse
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--skip-cache", action="store_true", help="Use already downloaded Mathlib artifacts")
parser.add_argument("--skip-paper", action="store_true", help="Verify code without running XeLaTeX")
parser.add_argument("--paper-only", action="store_true", help="Rebuild documents using an unchanged, verified code state")
args = parser.parse_args()
env = dict(os.environ, PATH=str(Path.home() / ".elan/bin") + os.pathsep + os.environ.get("PATH", ""))
env["MATHLIB_CACHE_DIR"] = str(ROOT / "lean/.cache")
env["PYTHONUNBUFFERED"] = "1"
revision = None
if (ROOT.parent / ".git").exists():
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT.parent, text=True).strip()
report = {
    "verified_at_utc": datetime.now(timezone.utc).isoformat(),
    "base_commit": revision,
    "platform": {"system": platform.system(), "release": platform.release(), "machine": platform.machine()},
    "python": platform.python_version(),
    "packages": {name: importlib.metadata.version(name) for name in ("numpy", "scipy", "matplotlib")},
    "stages": [],
}
if args.paper_only:
    report = json.loads((ROOT / "reproduction.json").read_text())
    for relative, expected in report["source_sha256"].items():
        actual = hashlib.sha256((ROOT / relative).read_bytes()).hexdigest()
        if actual != expected:
            raise SystemExit(f"Code changed since verification: {relative}; run the full reproduction")
    if not all(stage["exit_code"] == 0 for stage in report["stages"]):
        raise SystemExit("Previous verification contains a failed stage; run the full reproduction")
    report["base_commit"] = report.pop("source_commit", report.get("base_commit"))
    for stage in report["stages"]:
        stage["command"] = ["python" if str(item).endswith("/bin/python") else item for item in stage["command"]]
    report["document_verified_at_utc"] = datetime.now(timezone.utc).isoformat()

def run(name, command, logfile, cwd=ROOT, timeout=1800):
    print(f"Running {name} ...", flush=True)
    start = time.monotonic()
    log = ROOT / logfile
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w") as stream:
        result = subprocess.run(command, cwd=cwd, env=env, stdout=stream,
                                stderr=subprocess.STDOUT, timeout=timeout)
    report["stages"] = [stage for stage in report["stages"] if stage["name"] != name]
    report["stages"].append({"name": name, "command": ["python" if item == sys.executable else item for item in command],
                             "log": logfile, "exit_code": result.returncode,
                             "elapsed_seconds": round(time.monotonic() - start, 2)})
    (ROOT / "reproduction.json").write_text(json.dumps(report, indent=2) + "\n")
    if result.returncode:
        print((ROOT / logfile).read_text()[-5000:], file=sys.stderr)
        raise SystemExit(f"{name} failed; see {logfile}")
    print(f"Passed {name}", flush=True)

py = sys.executable
if not args.skip_cache and not args.paper_only:
    imports = [line.split()[1] for line in (ROOT / "lean/QFINoise/Basic.lean").read_text().splitlines()
               if line.startswith("import ")]
    run("Mathlib cache", ["lake", "exe", "cache", "get", *imports], "tmp/cache_output.txt", ROOT / "lean")
if not args.paper_only:
    run("numerics", [py, "numerics.py"], "numerics_output.txt")
    run("lemma checks", [py, "tests/test_lean_lemmas.py"], "tests/test_output.txt")
    run("SDE checks", [py, "sde_connections.py"], "sde_connections_output.txt")
    run("Lean build and axiom audit", ["bash", "check.sh"], "lean/check_output.txt", ROOT / "lean")
    run("mutation checks", [py, "scripts/check_mutants.py"], "lean/mutant_check_output.txt")
    run("claim checks", [py, "verify_claims.py"], "verify_output.txt")
    run("figures", [py, "figures.py"], "figures_output.txt")
run("paper inputs", [py, "scripts/prepare_paper.py"], "paper/prepare_output.txt")
if not args.skip_paper:
    run("LaTeX", ["latexmk", "-xelatex", "-interaction=nonstopmode", "-halt-on-error",
                  "qfi_concurrent_noise_hal.tex"], "tmp/compile_output.txt", ROOT / "paper")
    run("standalone archives", [py, "scripts/package.py"], "package_output.txt")
    run("standalone LaTeX check", [py, "hal_compile_check.py", "dist/hal_sources.zip", "tmp/halcheck"],
        "paper/hal_compile_check_output.txt")
report["source_sha256"] = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                           for p in [ROOT / "numerics.py", ROOT / "figures.py", ROOT / "verify_claims.py",
                                     ROOT / "lean/QFINoise/Basic.lean", ROOT / "lean/lake-manifest.json"]}
(ROOT / "reproduction.json").write_text(json.dumps(report, indent=2) + "\n")
if not args.skip_paper:
    # Include the finished report rather than the earlier, partially populated version.
    subprocess.run([py, "scripts/package.py"], cwd=ROOT, env=env, check=True)
print("All requested reproduction stages passed.")
