import WavePlane
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

/-! # Simultaneous periods of two planar incident waves -/

open Set Filter Topology InnerProductSpace
open scoped RealInnerProductSpace
noncomputable section

namespace Schiffer.Wave

private theorem plane_add (p : Wave ℂ) (x y : ℂ) :
    p.plane (x+y) = p.plane x * p.plane y := by
  simp only [plane,inner_add_left,mul_add,Complex.ofReal_add,add_mul,Complex.exp_add]

private theorem common_period (p r : Wave ℂ) :
    ∃ w : ℂ, w ≠ 0 ∧ p.plane w = 1 ∧ r.plane w = 1 := by
  let e := Complex.I * p.d
  have he : e ≠ 0 := mul_ne_zero Complex.I_ne_zero <| norm_ne_zero_iff.mp (by rw [p.unit]; norm_num)
  have orth : ⟪e,p.d⟫_ℝ = 0 := by
    rw [real_inner_comm]
    exact real_inner_I_smul_self ℂ _
  by_cases hz : r.k * ⟪e,r.d⟫_ℝ = 0
  · exact ⟨e,he,by rw [plane,orth]; simp,by rw [plane,hz]; simp⟩
  · let t := (2 * Real.pi)/(r.k * ⟪e,r.d⟫_ℝ)
    have ht : t ≠ 0 := div_ne_zero (by positivity) hz
    refine ⟨t • e,smul_ne_zero ht he,by rw [plane,real_inner_smul_left,orth]; simp,?_⟩
    have angle : r.k * (t * ⟪e,r.d⟫_ℝ) = 2 * Real.pi := by
      rw [mul_left_comm]
      exact div_mul_cancel₀ _ hz
    rw [plane,real_inner_smul_left,angle,Complex.ofReal_mul,Complex.ofReal_ofNat,Complex.exp_two_pi_mul_I]

/-- A real part of a fixed combination of two planar incident waves that
tends to zero at infinity vanishes everywhere. -/
theorem plane_pair_re_eq_zero {p r : Wave ℂ} (_hk : r.k = p.k) (A B : ℂ)
    (lim : Tendsto (fun x => (A*p.plane x + B*r.plane x).re) (cocompact ℂ) (𝓝 0))
    (x : ℂ) : (A*p.plane x+B*r.plane x).re=0 := by
  obtain ⟨w,hw,hp,hr⟩ := common_period p r
  let y (n : ℕ) := x + n • w
  have periods (s : Wave ℂ) (h : s.plane w = 1) (n : ℕ) : s.plane (y n) = s.plane x := by
    induction n with
    | zero => simp [y]
    | succ n ih =>
      change s.plane (x + (n+1) • w) = _
      rw [add_nsmul,one_nsmul,← add_assoc,plane_add,h,mul_one]
      exact ih
  have escape : Tendsto y atTop (cocompact ℂ) := by
    rw [← Metric.cobounded_eq_cocompact,← tendsto_norm_atTop_iff_cobounded]
    apply tendsto_atTop_mono (f := fun n : ℕ => (n:ℝ)*‖w‖ - ‖x‖)
    · intro n
      have h := norm_sub_norm_le (n • w) (-x)
      rw [← Nat.cast_smul_eq_nsmul ℝ,norm_smul,Real.norm_natCast,norm_neg,sub_neg_eq_add] at h
      simpa [y,add_comm] using h
    · exact tendsto_atTop_add_const_right _ _ (tendsto_natCast_atTop_atTop.atTop_mul_const
        (norm_pos_iff.mpr hw))
  have hz := lim.comp escape
  have const : Tendsto (fun _ : ℕ => (A*p.plane x+B*r.plane x).re) atTop (𝓝 0) := by
    simpa only [Function.comp_def,periods p hp,periods r hr] using hz
  exact tendsto_nhds_unique tendsto_const_nhds const

end Schiffer.Wave
