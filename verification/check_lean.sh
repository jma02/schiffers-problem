#!/usr/bin/env bash
# Usage from a shell with Lean 4.24.0 on PATH
#   bash verification/check_lean.sh /absolute/path/to/mathlib4
set -euo pipefail

repo=$(cd "$(dirname "$0")/.." && pwd)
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
tmp=$(mktemp -d)
trap 'rm -f "$tmp"/Audit*.lean "$tmp"/Audit*.log; rmdir "$tmp"' EXIT

check_module() {
    local name="$1" ns="$2" thm
    shift 2
    local file="$tmp/Audit$name.lean"
    local log="$tmp/Audit$name.log"
    printf '\nChecking OneWave%s\n' "$name"
    cp "$repo/OneWave$name.lean" "$file"
    printf '\n' >>"$file"
    for thm in "$@"; do
        printf '#print axioms %s.%s\n' "$ns" "$thm" >>"$file"
    done
    lean "$file" | tee "$log"
    if grep -Eq 'sorryAx|declaration uses .sorry.' "$log"; then
        echo 'Unfinished proof detected' >&2
        exit 1
    fi
}

check_module Modes OneWaveModes fourier_bounded_inverse_l1 paired_tsum assemble_paired
check_module Nicholson OneWave.Nicholson nicholson_integrable nicholson_strict_order_ratio fourier_mode_inputs
check_module Substitution OneWaveSubstitution modes_to_algebra evaluate_substitute outgoing_mode_bounds regular_mode_bounds
check_module Array OneWave.Array finite_ring_estimates
check_module Assembly OneWave.Assembly close_feedback full_list_card
check_module Row OneWave.Row row_fixed_point fixed_spacing_rows
check_module Layer OneWave.Layer absolute_bound radial_limit_varying traceOperator_tendsto coupled_inverse
check_module Wedge OneWave.Wedge reciprocal_prefix_separation conjugate_phase_from_pairings
check_module Projection OneWave.Projection im_eq_zero_on_closure exists_real_constant_on_closure analytic_laurent_of_no_negative_modes projected_laurent_eq_constant_coefficient inner_projection_forces_zero outer_flux_forces_zero
