"""Reject each deliberate mutation with Lean; record only compiler failures."""
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
LEAN = ROOT / "lean"
env = dict(os.environ, PATH=str(Path.home() / ".elan/bin") + os.pathsep + os.environ.get("PATH", ""))
records = []
for source in sorted((LEAN / "mutants").glob("*.lean")):
    result = subprocess.run(["lake", "env", "lean", str(source)], cwd=LEAN, env=env,
                            capture_output=True, text=True, timeout=600)
    errors = [line for line in result.stdout.splitlines() if "error:" in line]
    if result.returncode != 1 or not errors or "unknown module" in result.stdout.lower():
        raise RuntimeError(f"Unexpected mutation result for {source.name}: {result.stdout}{result.stderr}")
    first = errors[0].replace(str(LEAN) + "/", "")
    records.append(f"{source.stem}: exit 1, {len(errors)} error line(s); first: {first}")
(LEAN / "mutation_output.txt").write_text("\n".join(records) + "\n")
print("\n".join(records))
