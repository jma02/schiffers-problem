#!/usr/bin/env bash
# Usage from a shell with Lean 4.24.0 on PATH
#   bash verification/check_lean.sh /absolute/path/to/mathlib4
set -euo pipefail

sources=$(cd "$(dirname "$0")/lean" && pwd)
cd "${1:?Supply a built mathlib4 checkout for Lean 4.24.0.}"
pin=f897ebcf72cd16f89ab4577d0c826cd14afaafc7
test "$(git rev-parse HEAD)" = "$pin" || {
    printf 'Expected mathlib4 at %s\n' "$pin" >&2
    exit 1
}
lean --version | grep -F 'version 4.24.0,'
if [[ -z "${LEAN_PATH:-}" ]]; then
    LEAN_PATH=$(lake env printenv LEAN_PATH)
    export LEAN_PATH
fi
exec python3 "$sources/../check_lean.py" "$sources"
