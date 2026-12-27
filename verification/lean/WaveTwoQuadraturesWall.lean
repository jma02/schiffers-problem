import WaveOpenObstacle
import FiniteAgreementIndependent

/-! # Two distinct planes cannot cancel on an entire bounded obstacle wall

There is a nonzero direction orthogonal to the difference of the two
incident directions. Along that line the waves pick up the same phase.
Any cancellation on the wall therefore propagates into the interior,
and then to the entire plane.
-/

open Set Metric Filter Topology InnerProductSpace
open scoped Classical RealInnerProductSpace
open private Schiffer.Wave.plane_add Schiffer.Wave.plane_separates from FiniteAgreementIndependent
noncomputable section

namespace Schiffer.Wave

theorem two_planes_wall_zero {p r : Wave ℂ} {D : Set ℂ} (compact : IsCompact D)
    (nonempty : (interior D).Nonempty)
    (hk : r.k = p.k) (hd : r.d ≠ p.d) (A B : ℂ)
    (wall : ∀ x ∈ frontier D, A*p.plane x + B*r.plane x = 0) :
    A = 0 ∧ B = 0 := by
  let z := Complex.I * (r.d - p.d)
  have nz : z ≠ 0 := mul_ne_zero Complex.I_ne_zero (sub_ne_zero.mpr hd)
  have orth : ⟪z,r.d⟫_ℝ = ⟪z,p.d⟫_ℝ := by
    rw [← sub_eq_zero,← inner_sub_right,real_inner_comm]
    exact real_inner_I_smul_self ℂ (r.d - p.d)
  have phase (t : ℝ) : r.plane (t • z) = p.plane (t • z) := by
    simp only [plane,real_inner_smul_left,orth,hk]
  let f (x : ℂ) := A*p.plane x + B*r.plane x
  have vanishes (x : ℂ) (hx : x ∈ interior D) : f x = 0 := by
    have hit : ∃ t : ℝ, x + t • z ∈ frontier D := by
      by_contra! avoid
      have cont : Continuous (fun t : ℝ => x + t • z) := by fun_prop
      have all := FiniteList.no_cross (isPreconnected_range cont)
        (isOpen_interior (s:=D))
        ⟨x,⟨0,by simp⟩,hx⟩ (by
          rintro y hy ⟨t,rfl⟩
          exact avoid t (frontier_interior_subset hy))
      obtain ⟨M,hM⟩ := compact.isBounded.exists_norm_le
      let t := (M + ‖x‖ + 1) / ‖z‖
      have ht := hM _ (interior_subset (all (mem_range_self t)))
      have bound := norm_sub_le (x + t • z) x
      rw [add_sub_cancel_left,norm_smul, Real.norm_eq_abs] at bound
      have high := mul_le_mul_of_nonneg_right (le_abs_self t) (norm_nonneg z)
      rw [show t*‖z‖ = _ from div_mul_cancel₀ (M + ‖x‖ + 1) (norm_ne_zero_iff.mpr nz)] at high
      linarith
    obtain ⟨t,ht⟩ := hit
    have eq := wall _ ht
    rw [Schiffer.Wave.plane_add,Schiffer.Wave.plane_add,phase,← mul_assoc,← mul_assoc,← add_mul] at eq
    exact (mul_eq_zero.mp eq).resolve_right (Complex.exp_ne_zero _)
  have analytic : AnalyticOnNhd ℝ f univ := fun x _ =>
    (analyticAt_const.mul (p.plane_analytic x)).add (analyticAt_const.mul (r.plane_analytic x))
  obtain ⟨a,ha⟩ := nonempty
  have localZero : f =ᶠ[𝓝 a] 0 := by
    filter_upwards [isOpen_interior.mem_nhds ha] with x hx using vanishes x hx
  have all (x : ℂ) : f x = 0 :=
    analytic.eqOn_zero_of_preconnected_of_eventuallyEq_zero isPreconnected_univ
      (mem_univ a) localZero (mem_univ x)
  have sum : A+B = 0 := by simpa [f,plane] using all 0
  obtain ⟨y,hy⟩ := Schiffer.Wave.plane_separates hk hd
  have prod : B*(r.plane y-p.plane y) = 0 := by
    have h := all y
    unfold f at h
    linear_combination h - p.plane y * sum
  have hb := (mul_eq_zero.mp prod).resolve_right (sub_ne_zero.mpr hy)
  exact ⟨by simpa [hb] using sum,hb⟩

end Schiffer.Wave
