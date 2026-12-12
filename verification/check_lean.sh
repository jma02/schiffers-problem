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
tmp=$(mktemp -d)
trap 'rm -f "$tmp"/Audit*.lean "$tmp"/Audit*.log; rmdir "$tmp"' EXIT

check_module() {
    local name="$1" ns="$2" thm
    shift 2
    local file="$tmp/Audit$name.lean"
    local log="$tmp/Audit$name.log"
    printf '\nChecking %s\n' "$name"
    cp "$sources/$name.lean" "$file"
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

check_module finite_list_count Schiffer fin_injection_bound ChamberCharges.pathBound \
    Tree.longestPath Tree.leafCount_le_pow_height Tree.generalWitness Tree.generalBound \
    Tree.spineCount Tree.connectedBound finite_of_uniform_bound
check_module OneWaveModes OneWaveModes fourier_bounded_inverse_l1 paired_tsum assemble_paired countable_bad_radii all_orders_separated choose_radius_and_inverse
check_module OneWaveNicholson OneWave.Nicholson nicholson_integrable nicholson_strict_order_ratio fourier_mode_inputs
check_module OneWaveSubstitution OneWaveSubstitution modes_to_algebra evaluate_substitute outgoing_mode_bounds regular_mode_bounds
check_module OneWaveArray OneWave.Array finite_ring_estimates
check_module OneWaveReturn OneWave.Return solve_with_return exact_member_of_closure
check_module OneWaveAssembly OneWave.Assembly close_feedback full_list_card
check_module OneWaveRow OneWave.Row row_fixed_point fixed_spacing_rows
check_module OneWaveLayer OneWave.Layer absolute_bound radial_limit_varying traceOperator_tendsto coupled_inverse
check_module OneWaveWedge OneWave.Wedge reciprocal_prefix_separation conjugate_phase_from_pairings
check_module OneWaveProjection OneWave.Projection im_eq_zero_on_closure exists_real_constant_on_closure analytic_laurent_of_no_negative_modes projected_laurent_eq_constant_coefficient inner_projection_forces_zero outer_flux_forces_zero
check_module OneWaveFrequency OneWave.Frequency isolated_coefficient_eq_zero coefficient_eq_zero_of_isolated coefficients_eq_zero coefficient_eq_zero_of_re_tendsto
check_module OneWaveRing OneWave.Ring rounding_identity exists_rounded_subset ring_rounding_bound half_singleton_sharp two_ring_coefficients
check_module OneWaveHard OneWave.Hard reconstruct_normal normal_residual_bound normal_eq_zero degenerate_current_example covariant_current physical_neumann_of_gauge neumann_on_radial_graph row_det_ne_iff arg_conjugate_quotient bessel_derivative_phase_strictAnti high_mode_ratios_ne modalRow_det_ne_iff first_mode_ratio_ne first_mode_at_critical_radius second_mode_at_critical_radius all_modes_eventually_separated
check_module OneWaveStream OneWave.Stream meets_boundary one_crossing two_crossings current_tangent_pos phase_gain
