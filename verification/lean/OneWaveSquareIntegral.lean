import OneWaveSquareCut
import OneWaveSquareScale
import Mathlib.MeasureTheory.Measure.Lebesgue.Complex
import Mathlib.MeasureTheory.Integral.Prod

/-! # Cartesian mass and energy integrals on the sine square -/

open Set Real MeasureTheory
noncomputable section

namespace Schiffer.Square

private abbrev side := Icc (0:ℝ) π
private abbrev closedBox := Complex.equivRealProdCLM ⁻¹' (side ×ˢ side)

private theorem closedBox_compact : IsCompact closedBox :=
  Complex.equivRealProdCLM.toHomeomorph.isCompact_preimage.mpr (isCompact_Icc.prod isCompact_Icc)

private theorem box_subset_closedBox : box ⊆ closedBox :=
  fun _ h => ⟨Ioo_subset_Icc_self h.1,Ioo_subset_Icc_self h.2⟩

theorem box_bounded : Bornology.IsBounded box :=
  closedBox_compact.isBounded.subset box_subset_closedBox

private theorem integrable_on_plane {f : ℂ → ℝ} (hf : Continuous f)
    (out : ∀ z ∉ closedBox, f z = 0) : Integrable f volume := by
  apply hf.integrable_of_hasCompactSupport
  apply HasCompactSupport.of_support_subset_isCompact closedBox_compact
  exact fun z hz => by_contra fun h => hz (out z h)

/-- On the closed square both orders of Cartesian integration give the
integral on the plane. Values on its frontier are allowed. -/
private theorem cartesian_integrals {f : ℂ → ℝ} (hf : Continuous f)
    (out : ∀ z ∉ closedBox, f z = 0) :
    (∫ z : ℂ, f z) = (∫ x in side, ∫ y in side, f ⟨x,y⟩) ∧
    (∫ z : ℂ, f z) = (∫ y in side, ∫ x in side, f ⟨x,y⟩) := by
  let g (p : ℝ × ℝ) := f ⟨p.1,p.2⟩
  have hg : Continuous g := hf.comp Complex.equivRealProdCLM.symm.continuous
  have prod : (∫ z : ℂ, f z) = ∫ z in side ×ˢ side, g z ∂volume.prod volume := by
    calc
      _ = ∫ z : ℝ × ℝ, g z :=
        Complex.volume_preserving_equiv_real_prod.integral_comp' g
      _ = _ := (setIntegral_eq_integral_of_forall_compl_eq_zero
        (fun z (hz : z ∉ side ×ˢ side) => out ⟨z.1,z.2⟩ hz)).symm
  constructor
  · exact prod.trans (setIntegral_prod g (hg.continuousOn.integrableOn_compact
      (isCompact_Icc.prod isCompact_Icc)))
  · apply prod.trans
    rw [←setIntegral_prod_swap side side g]
    exact setIntegral_prod (fun z => g z.swap)
      ((hg.comp continuous_swap).continuousOn.integrableOn_compact (isCompact_Icc.prod isCompact_Icc))

theorem square_integral {f : ℂ → ℝ} (hf : Continuous f) (out : ∀ z ∉ box, f z = 0) :
    (∫ z : ℂ, f z) = ∫ x in Icc (0:ℝ) π, ∫ y in Icc (0:ℝ) π, f ⟨x,y⟩ :=
  (cartesian_integrals hf (fun z hz => out z (fun h => hz (box_subset_closedBox h)))).1

theorem energy_square {f : ℂ → ℝ} (hf : ContDiff ℝ 1 f) (out : ∀ z ∉ box, f z = 0) :
    (∫ z : ℂ, ‖fderiv ℝ f z‖ ^ 2) =
      (∫ y in Icc (0:ℝ) π, ∫ x in Icc (0:ℝ) π, (fderiv ℝ f ⟨x,y⟩ 1)^2) +
      (∫ x in Icc (0:ℝ) π, ∫ y in Icc (0:ℝ) π, (fderiv ℝ f ⟨x,y⟩ Complex.I)^2) := by
  let g (e z : ℂ) := (fderiv ℝ f z e)^2
  have cont (e) : Continuous (g e) := ((hf.continuous_fderiv le_rfl).clm_apply continuous_const).pow 2
  have vanish (e z : ℂ) (hz : z ∉ closedBox) : g e z = 0 := by
    have eq : f =ᶠ[nhds z] fun _ => 0 :=
      Filter.mem_of_superset (closedBox_compact.isClosed.isOpen_compl.mem_nhds hz)
        (fun y hy => out y (fun h => hy (box_subset_closedBox h)))
    simp [g,eq.fderiv_eq]
  simp_rw [norm_sq_components]
  change (∫ z : ℂ, g 1 z + g Complex.I z) = _
  rw [integral_add (integrable_on_plane (cont 1) (vanish 1))
    (integrable_on_plane (cont Complex.I) (vanish Complex.I))]
  exact congrArg₂ (· + ·) (cartesian_integrals (cont 1) (vanish 1)).2
    (cartesian_integrals (cont Complex.I) (vanish Complex.I)).1

theorem mass_pos {u : ℂ → ℝ} (hu : Continuous u) (out : ∀ z ∉ box, u z = 0)
    (nz : u ≠ 0) : 0 < ∫ z : ℂ, (u z)^2 := by
  obtain ⟨x,hx⟩ := Function.ne_iff.mp nz
  apply integral_pos_of_integrable_nonneg_nonzero (hu.pow 2)
    (integrable_on_plane (hu.pow 2) (fun z hz => by
      rw [out z (fun h => hz (box_subset_closedBox h))]
      norm_num)) (fun y => sq_nonneg (u y)) (pow_ne_zero 2 hx)

end Schiffer.Square
