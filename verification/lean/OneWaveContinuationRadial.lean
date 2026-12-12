import OneWaveContinuationModes

/-! # Constructing both graph equations from the signed radial expansion -/

noncomputable section
open Filter Set Metric Topology
open scoped NNReal ComplexConjugate
namespace OneWave.Angular
open Wiener Derivative Graph

variable {P : Type} [NormedAddCommGroup P] [NormedSpace ℝ P]
local notation "V" => Coefficients × P

/-- Scalar radial input before continuing either graph equation in the Wiener algebra. -/
structure RadialData (r : Radii) (j : ℝ) (H : ℕ → ℝ → ℂ)
    (u : V → ℂ → ℂ) (v₀ : V) where
  δ : ℝ≥0
  positive : 0 < δ
  radius : ℂ → ℂ
  radial : ℤ → ℂ → V →L[ℝ] ℂ
  sharp : ℤ → ℂ → V →L[ℝ] ℂ
  radius_zero : radius 0 = (j : ℂ)
  radius_ne : ∀ s ∈ closedBall 0 (δ:ℝ), radius s ≠ 0
  radius_hol : DiffContOnCl ℂ radius (ball 0 (δ:ℝ))
  radial_hol : ∀ m v, DiffContOnCl ℂ (fun s => radial m s v) (ball 0 (δ:ℝ))
  sharp_hol : ∀ m v, DiffContOnCl ℂ (fun s => sharp m s v) (ball 0 (δ:ℝ))
  direct_bound : Majorized r (fun m => m-1) (directAmp radius radial) δ
  sharp_bound : Majorized r (fun m => 1-m) (sharpAmp radius sharp) δ
  physical : ∀ z, r.inner ≤ ‖z‖ ∧ ‖z‖ ≤ r.outer → ‖displacement j z‖ < δ →
    radius (displacement j z) = (‖z‖ : ℂ) ∧ ∀ v,
      (∀ m, sharp m (displacement j z) v = conj (radial m (displacement j z) v)) ∧
      HasSum (fun m => radial m (displacement j z) v * (z/(‖z‖:ℂ))^m) (u v z)
  frozen : ∀ (C : Coefficients) m,
    radial m 0 (C,0) = radialCoefficient H r.inner j C m ∧
    sharp m 0 (C,0) = conj (radialCoefficient H r.inner j C m)
  reference : ∃ (f : ℝ → ℝ) (c : ℝ), c ≠ 0 ∧ f 0 = 0 ∧ HasDerivAt f c 0 ∧
    ∀ᶠ t : ℝ in 𝓝 0, ∀ m : ℤ,
      radial m t v₀ = (if m=1 then radius t * (f t : ℂ) else 0) ∧
      sharp m t v₀ = radial m t v₀

private theorem hol_zpow {R : ℂ → ℂ} {δ : ℝ≥0} (hr : DiffContOnCl ℂ R (ball 0 (δ:ℝ)))
    (hne : ∀ s ∈ closedBall 0 (δ:ℝ), R s ≠ 0) (m : ℤ) :
    DiffContOnCl ℂ (fun s => R s ^ m) (ball 0 (δ:ℝ)) :=
  DiffContOnCl.mk_ball (hr.differentiableOn.zpow (.inl fun s hs => hne s (ball_subset_closedBall hs)))
    (hr.continuousOn_ball.zpow₀ m fun s hs => .inl (hne s hs))

private def half : ℂ := 2⁻¹
private def invTwoI : ℂ := (2*Complex.I)⁻¹

/-- The scalar radial families determine the Wiener-valued continuation, its
physical values, its projected derivative, and its simple real root. -/
noncomputable def RadialData.continuation {r : Radii} {j : ℝ} {H : ℕ → ℝ → ℂ}
    {u : V → ℂ → ℂ} {v₀ : V} (D : RadialData r j H u v₀) : Graph.Continuation r j H u v₀ := by
  classical
  apply Classical.choice
  let F := Classical.choose (realize r (a := directAmp D.radius D.radial)
    (fun m v => (hol_zpow D.radius_hol D.radius_ne (-m)).smul (D.radial_hol m v)) D.direct_bound)
  have hF := Classical.choose_spec (realize r (a := directAmp D.radius D.radial)
    (fun m v => (hol_zpow D.radius_hol D.radius_ne (-m)).smul (D.radial_hol m v)) D.direct_bound)
  let G := Classical.choose (realize r (a := sharpAmp D.radius D.sharp)
    (fun m v => (hol_zpow D.radius_hol D.radius_ne (m-2)).smul (D.sharp_hol m v)) D.sharp_bound)
  have hG := Classical.choose_spec (realize r (a := sharpAmp D.radius D.sharp)
    (fun m v => (hol_zpow D.radius_hol D.radius_ne (m-2)).smul (D.sharp_hol m v)) D.sharp_bound)
  change OnDisk r F D.δ ∧ _ at hF
  change OnDisk r G D.δ ∧ _ at hG
  let A₁ (s : ℂ) := half • F s + half • G s
  let A₂ (s : ℂ) := invTwoI • F s + (-invTwoI) • G s
  have hz : (0:ℂ) ∈ closedBall 0 (D.δ:ℝ) := mem_closedBall_self D.δ.coe_nonneg
  have hpos : 0 < (D.δ:ℝ) := D.positive
  obtain ⟨f,c,hc,hzero,hd,hmode⟩ := D.reference
  have hball : ∀ᶠ t : ℝ in 𝓝 0, (t : ℂ) ∈ closedBall 0 (D.δ:ℝ) := by
    filter_upwards [ball_mem_nhds (0:ℝ) hpos] with t ht
    simpa using (show ‖t‖ ≤ D.δ from (mem_ball_zero_iff.mp ht).le)
  have href : ∀ᶠ t : ℝ in 𝓝 0, A₁ t v₀ = f t • (1:A r) ∧ A₂ t v₀ = 0 := by
    filter_upwards [hball,hmode] with t ht hm
    have hn := D.radius_ne _ ht
    have h1 := single_reference (r := r) (e := fun m => m-1) (by norm_num) (hF.2 v₀ _ ht)
      (fun m h => by simp [directAmp,(hm m).1,h])
    have h2 := single_reference (r := r) (e := fun m => 1-m) (by norm_num) (hG.2 v₀ _ ht)
      (fun m h => by simp [sharpAmp,(hm m).2,(hm m).1,h])
    have ha : directAmp D.radius D.radial 1 t v₀ = (f t:ℂ) := by
      simp [directAmp,(hm 1).1,hn]
    have hb : sharpAmp D.radius D.sharp 1 t v₀ = (f t:ℂ) := by
      simp [sharpAmp,(hm 1).2,(hm 1).1,hn]
    rw [ha] at h1
    rw [hb] at h2
    change half • F _ v₀ + half • G _ v₀ = _ ∧ invTwoI • F _ v₀ + (-invTwoI) • G _ v₀ = 0
    rw [h1,h2,← add_smul,← add_smul,add_neg_cancel,zero_smul]
    simp [half,show (2:ℂ)⁻¹ + 2⁻¹ = 1 by norm_num]
  refine ⟨{
    realPart := A₁
    imagPart := A₂
    realFamily := (hF.1.combine r hG.1 half half).scalarFamily r D.positive
    imagFamily := (hF.1.combine r hG.1 invTwoI (-invTwoI)).scalarFamily r D.positive
    realZero := ?_
    imagZero := ?_
    simple := ⟨c,hc,?_⟩
    flat := ?_
    physical := ⟨D.δ,hpos,?_⟩
    coeff_zero := ?_ }⟩
  · simpa [hzero] using (href.self_of_nhds).1
  · simpa using (href.self_of_nhds).2
  · exact (hd.smul_const (1:A r)).congr_of_eventuallyEq (href.mono fun t ht => ht.1)
  · exact (hasDerivAt_const (0:ℝ) (0:A r)).congr_of_eventuallyEq (href.mono fun t ht => ht.2)
  · intro z hz' hδ v
    obtain ⟨hr,hu⟩ := D.physical z hz' hδ
    have hs := mem_closedBall_zero_iff.mpr hδ.le
    obtain ⟨hd',hs'⟩ := physical_values hz' hr (hu v).1 (hu v).2 (hF.2 v _ hs) (hG.2 v _ hs)
    change eval r z hz' (F _ v) = _ at hd'
    change eval r z hz' (G _ v) = _ at hs'
    change eval r z hz' (half • F _ v + half • G _ v) = _ ∧ eval r z hz' (invTwoI • F _ v + (-invTwoI) • G _ v) = _
    simp only [map_add,map_smul,smul_eq_mul,hd',hs',Complex.re_eq_add_conj,Complex.im_eq_sub_conj]
    unfold half invTwoI
    constructor <;> ring
  · intro C t
    have hd' := coeff_of_sum (r := r) (e := fun m => m-1) (by intro x y h; dsimp at h; omega)
      (hF.2 (C,0) _ hz) (t+1)
    have hs' := coeff_of_sum (r := r) (e := fun m => 1-m) (by intro x y h; dsimp at h; omega)
      (hG.2 (C,0) _ hz) (1-t)
    simp only [add_sub_cancel_right,sub_sub_cancel] at hd' hs'
    change coeff r (F 0 (C,0)) t = _ at hd'
    change coeff r (G 0 (C,0)) t = _ at hs'
    change coeffL r t (invTwoI • F 0 (C,0) + (-invTwoI) • G 0 (C,0)) = _
    simp only [map_add,map_smul,coeffL_apply,hd',hs',directAmp,sharpAmp,ContinuousLinearMap.smul_apply,
      smul_eq_mul,(D.frozen _ _).1,(D.frozen _ _).2,D.radius_zero,traceCoefficient,invTwoI]
    rw [show -(t+1) = -t-1 by omega,show 1-t-2 = -t-1 by omega]
    ring

end OneWave.Angular
