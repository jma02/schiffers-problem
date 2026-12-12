#!/usr/bin/env bash
# From a configured Lake project run "make check-lean" at the repository root.
# To use a separate checkout with Lean 4.24.0 on PATH, run
#   bash verification/check_lean.sh /absolute/path/to/mathlib4
set -euo pipefail

sources=$(cd "$(dirname "$0")/lean" && pwd)
if [[ -x "$sources/.lake/toolchain/bin/lean" ]] && ! command -v lean >/dev/null; then
    export PATH="$sources/.lake/toolchain/bin:$PATH"
fi
mathlib=${1:-"$sources/.lake/packages/mathlib"}
if [[ ! -d "$mathlib" ]] || ! command -v lean >/dev/null; then
    printf '%s\n' 'Use the pinned Lean toolchain and build mathlib in verification/lean, or supply a built mathlib checkout.' >&2
    exit 1
fi
pin=f897ebcf72cd16f89ab4577d0c826cd14afaafc7
test "$(git -C "$mathlib" rev-parse HEAD)" = "$pin" || {
    printf 'Expected mathlib4 at %s\n' "$pin" >&2
    exit 1
}
# When Lake manages the dependencies, their paths are relative to the project.
# For a standalone mathlib checkout, ask that checkout for its own search path.
if [[ $# -eq 0 ]]; then
    cd "$sources"
else
    cd "$mathlib"
fi
lean --version | grep -F 'version 4.24.0,'
if [[ -z "${LEAN_PATH:-}" ]]; then
    LEAN_PATH=$(lake env printenv LEAN_PATH)
    export LEAN_PATH
fi
exec python3 "$sources/../check_lean.py" "$sources"
