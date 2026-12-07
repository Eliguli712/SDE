#!/usr/bin/env bash
# Build the pinned project, recheck its analytic core, and audit the trusted axioms.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
export PATH="$HOME/.elan/bin:$PATH"
cd "$HERE"
start=$(date +%s)
lake build > build_output.txt 2>&1
{
  echo '$ lean --version'
  lean --version
  echo "Mathlib: v4.35.0 @ $(git -C .lake/packages/mathlib rev-parse HEAD)"
  echo '$ lake env lean -DwarningAsError=true QFINoise/Basic.lean'
} > "$HERE/lean_output.txt"
code=0
lake env lean -DwarningAsError=true QFINoise/Basic.lean >> lean_output.txt 2>&1 || code=$?
echo "exit code: $code   elapsed: $(( $(date +%s) - start )) s" >> "$HERE/lean_output.txt"
cat "$HERE/lean_output.txt"
if [ "$code" -ne 0 ]; then exit "$code"; fi
python3 - <<'PY'
import re
from pathlib import Path
log = Path('lean_output.txt').read_text()
audits = re.findall(r'depends on axioms: \[([^\]]*)\]', log)
allowed = {'propext', 'Classical.choice', 'Quot.sound'}
assert len(audits) == 3 and all(set(a.replace(' ', '').split(',')) <= allowed for a in audits), log
assert not re.search(r'\b(error|warning|sorryAx)\b', log), log
PY
