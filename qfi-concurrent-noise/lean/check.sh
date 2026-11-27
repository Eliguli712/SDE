#!/usr/bin/env bash
# Compile QFINoise/Basic.lean against the local Mathlib checkout and save the compiler output.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
MATHLIB="${MATHLIB:-/root/lean/mathlib4}"
export PATH="${LEAN_BIN:-/root/lean/lean-4.35.0-linux/bin}:$PATH"
cd "$MATHLIB"
start=$(date +%s)
{
  echo "\$ lean --version"; lean --version
  echo "Mathlib: $(git -C "$MATHLIB" describe --tags 2>/dev/null || true) @ $(git -C "$MATHLIB" rev-parse --short HEAD)"
  echo "\$ lake env lean QFINoise/Basic.lean"
} > "$HERE/lean_output.txt"
lake env lean "$HERE/QFINoise/Basic.lean" >> "$HERE/lean_output.txt" 2>&1
code=$?
echo "exit code: $code   elapsed: $(( $(date +%s) - start )) s" >> "$HERE/lean_output.txt"
cat "$HERE/lean_output.txt"
exit $code
