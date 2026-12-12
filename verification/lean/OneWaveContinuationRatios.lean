import OneWaveContinuationRadius
import Mathlib.Analysis.Calculus.Deriv.Star

/-! # Continuation from the original outgoing and regular radial ratios

The reflected branch is obtained by Schwarz reflection of the direct branch.
All estimates concern scalar radial functions on a neighborhood of j.
-/

noncomputable section
open Filter Set Metric Topology
open scoped NNReal ComplexConjugate
namespace OneWave.Angular
open Wiener Derivative Graph

variable {P : Type} [NormedAddCommGroup P] [NormedSpace ℝ P]
local notation "V" => Coefficients × P

private def coordinate (i : ℤ) : Coefficients →L[ℝ] ℂ :=
  LinearMap.mkContinuous {
    toFun := fun f => f i
    map_add' := fun _ _ => rfl
    map_smul' := fun _ _ => rfl } 1 fun v => by simpa using lp.norm_apply_le_norm one_ne_zero v i

/-- Angular amplitude with scalar outgoing and regular radial factors. -/
def radialMode (out reg : ℕ → ℂ → ℂ) (read : ℤ → P →L[ℝ] ℂ) (m : ℤ) (w : ℂ) : V →L[ℝ] ℂ :=
  out m.natAbs w • ((coordinate m).comp (ContinuousLinearMap.fst ℝ Coefficients P)) +
    reg m.natAbs w • ((read m).comp (ContinuousLinearMap.snd ℝ Coefficients P))

@[simp] theorem radialMode_apply (out reg : ℕ → ℂ → ℂ) (read : ℤ → P →L[ℝ] ℂ)
    (m : ℤ) (w : ℂ) (v : V) : radialMode out reg read m w v =
      out m.natAbs w*v.1 m + reg m.natAbs w*read m v.2 := rfl

/-- Fixed-radius data and the large-order scalar bounds on a complex neighborhood. -/
structure Ratios (r : Radii) (j L : ℝ) (H : ℕ → ℝ → ℂ) (u : V → ℂ → ℂ) (v₀ : V) where
  out : ℕ → ℂ → ℂ
  reg : ℕ → ℂ → ℂ
  read : ℤ → P →L[ℝ] ℂ
  read_bound : ∀ m p, ‖read m p‖ ≤ ‖p‖
  ε : ℝ
  positive : 0 < ε
  hol_out : ∀ n, DifferentiableOn ℂ (out n) (ball (j:ℂ) ε)
  hol_reg : ∀ n, DifferentiableOn ℂ (reg n) (ball (j:ℂ) ε)
  bound : ∃ K : ℝ, 0 ≤ K ∧ ∀ n w, w ∈ ball (j:ℂ) ε →
    ‖out n w‖ ≤ K*(r.inner/‖w‖)^n ∧ ‖reg n w‖ ≤ K*(‖w‖/L)^n
  outgoing_at_j : ∀ n, out n j = H n j / H n r.inner
  field : ∀ z, r.inner ≤ ‖z‖ ∧ ‖z‖ ≤ r.outer → (‖z‖:ℂ) ∈ ball (j:ℂ) ε →
    ∀ v, HasSum (fun m => radialMode out reg read m ‖z‖ v * (z/(‖z‖:ℂ))^m) (u v z)
  reference : ∃ (Z : ℝ → ℝ) (d : ℝ), d ≠ 0 ∧ Z j = 0 ∧ HasDerivAt Z d j ∧
    ∀ᶠ x : ℝ in 𝓝 j, ∀ m : ℤ, radialMode out reg read m x v₀ = if m=1 then (Z x:ℂ) else 0

private theorem reflect_hol {f : ℂ → ℂ} {δ : ℝ≥0} (h : DiffContOnCl ℂ f (ball 0 (δ:ℝ))) :
    DiffContOnCl ℂ (fun s => conj (f (conj s))) (ball 0 (δ:ℝ)) := by
  apply DiffContOnCl.mk_ball
  · intro s hs
    have hs' : conj s ∈ ball 0 (δ:ℝ) := by simpa using hs
    simpa only [Complex.conj_conj,Function.comp_def] using
      ((h.differentiableOn.differentiableAt (isOpen_ball.mem_nhds hs')).conj_conj).differentiableWithinAt
        (s := ball 0 (δ:ℝ))
  · exact Complex.continuous_conj.continuousOn.comp
      (h.continuousOn_ball.comp Complex.continuous_conj.continuousOn (fun s hs => by simpa using hs))
      (mapsTo_univ ..)

private theorem norm_radius_conj (j : ℝ) (s : ℂ) : ‖radius j (conj s)‖ = ‖radius j s‖ := by
  let a : ℝ := 2⁻¹
  have h : (2:ℂ)⁻¹ = (a:ℂ) := by norm_num [a]
  have ha : 1+conj s = conj (1+s) := by simp
  simp only [radius,h,norm_mul,Complex.norm_cpow_real]
  rw [ha,Complex.norm_conj]

/-- Construct the continued Wiener equations from the scalar ratios of the
Fourier expansion and the strict inequalities for the reference radius. -/
noncomputable def Ratios.radialData {r : Radii} {j L : ℝ} {H : ℕ → ℝ → ℂ}
    {u : V → ℂ → ℂ} {v₀ : V} (D : Ratios r j L H u v₀) (hj : 0 < j)
    (hl : r.outer < L) (h₁ : r.inner*r.outer < j^2) (h₂ : j^2 < r.inner*L) :
    RadialData r j H u v₀ := by
  classical
  apply Classical.choice
  have h0 := Metric.continuousAt_iff.mp (radius_differentiableAt j (s := 0) (by norm_num)).continuousAt
    D.ε D.positive
  obtain ⟨e,he,he'⟩ := h0
  obtain ⟨δ,hδ,hed,hhol,b,hL⟩ := exists_radius_bounds r hj he hl h₁ h₂
  obtain ⟨K,hK,hbound⟩ := D.bound
  let R := radius j
  let B (m : ℤ) (s : ℂ) := radialMode D.out D.reg D.read m (R s)
  let S (m : ℤ) (s : ℂ) := Complex.conjCLE.toContinuousLinearMap.comp (B m (conj s))
  have hnear (s : ℂ) (hs : s ∈ closedBall 0 (δ:ℝ)) : R s ∈ ball (j:ℂ) D.ε := by
    simpa only [R,radius_zero,mem_ball] using he' ((mem_closedBall.mp hs).trans_lt hed)
  have hBR : RadialBound r δ R b.L K B := by
    intro v m s hs
    obtain ⟨ho,hr⟩ := hbound m.natAbs _ (hnear s hs)
    change ‖D.out _ _ * v.1 m + D.reg _ _ * D.read m v.2‖ ≤ _
    refine (norm_add_le _ _).trans ?_
    rw [norm_mul,norm_mul,hL]
    exact add_le_add ((mul_le_mul_of_nonneg_right ho (norm_nonneg _)).trans_eq (by ring))
      ((mul_le_mul hr (D.read_bound _ _) (norm_nonneg _) (mul_nonneg hK
        (pow_nonneg (div_nonneg (norm_nonneg _) ((r.positive.trans r.lt_outer).trans hl).le) _))).trans_eq (by ring))
  have hSR : RadialBound r δ R b.L K S := by
    intro v m s hs
    have hsc : conj s ∈ closedBall 0 (δ:ℝ) := by simpa using hs
    simpa only [S,ContinuousLinearMap.comp_apply,ContinuousLinearEquiv.coe_coe,Complex.conjCLE_apply,
      Complex.norm_conj,R,norm_radius_conj] using hBR v m (conj s) hsc
  have hB (m : ℤ) (v : V) : DiffContOnCl ℂ (fun s => B m s v) (ball 0 (δ:ℝ)) := by
    have hfun {f : ℂ → ℂ} (h : DifferentiableOn ℂ f (ball (j:ℂ) D.ε)) :
        DiffContOnCl ℂ (fun s => f (R s)) (ball 0 (δ:ℝ)) :=
      DiffContOnCl.mk_ball (h.comp hhol.differentiableOn fun s hs => hnear s (ball_subset_closedBall hs))
        (h.continuousOn.comp hhol.continuousOn_ball hnear)
    exact ((hfun (D.hol_out m.natAbs)).smul diffContOnCl_const).add
      ((hfun (D.hol_reg m.natAbs)).smul diffContOnCl_const)
  obtain ⟨Z,d,hd,hZ,hdZ,href⟩ := D.reference
  refine ⟨{
    δ := δ
    positive := hδ
    radius := R
    radial := B
    sharp := S
    radius_zero := radius_zero j
    radius_ne := fun s hs => norm_pos_iff.mp (b.nonzero s hs)
    radius_hol := hhol
    radial_hol := hB
    sharp_hol := fun m v => reflect_hol (hB m v)
    direct_bound := b.direct hK hBR
    sharp_bound := b.sharp hK hSR
    physical := ?_
    frozen := ?_
    reference := ?_ }⟩
  · intro z hz hs
    have hR := radius_physical hj z
    have hn := hnear _ (mem_closedBall_zero_iff.mpr hs.le)
    change radius j _ ∈ _ at hn
    rw [hR] at hn
    refine ⟨hR,fun v => ⟨fun m => ?_,?_⟩⟩
    · change conj (B m (conj (displacement j z)) v) = conj (B m (displacement j z) v)
      rw [displacement,Complex.conj_ofReal]
    · simpa only [B,R,hR] using D.field z hz hn v
  · intro C m
    simp [B,S,R,D.outgoing_at_j,radialCoefficient,mul_comm]
  · let x (t : ℝ) := j*Real.sqrt (1+t)
    refine ⟨fun t => Z (x t)/x t,d/2,by positivity,by simp [x,hZ],reference_derivative hj hdZ hZ,?_⟩
    have hx : Tendsto x (𝓝 0) (𝓝 j) := by
      have ha : Continuous x := by dsimp [x]; fun_prop
      simpa [x] using (ha.continuousAt (x := (0:ℝ))).tendsto
    have hab : ∀ᶠ t : ℝ in 𝓝 0, 0 < 1+t :=
      continuousAt_const.eventually_lt (continuousAt_const.add continuousAt_id) (by norm_num : (0:ℝ)<1+0)
    filter_upwards [hx.eventually href,hab] with t ht hab
    intro m
    have hx' := mul_pos hj (Real.sqrt_pos.mpr hab)
    have hr : R t = (x t:ℂ) := radius_real j t hab.le
    constructor
    · change radialMode _ _ _ m (R t) _ = _
      rw [hr,ht]
      split_ifs
      · have hn : (x t:ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr hx'.ne'
        push_cast
        field_simp
      · rfl
    · change conj (B m (conj (t:ℂ)) v₀) = B m t v₀
      rw [Complex.conj_ofReal]
      change conj (radialMode _ _ _ m (R t) v₀) = radialMode _ _ _ m (R t) v₀
      rw [hr,ht]
      split_ifs <;> simp

noncomputable def Ratios.continuation {r : Radii} {j L : ℝ} {H : ℕ → ℝ → ℂ}
    {u : V → ℂ → ℂ} {v₀ : V} (D : Ratios r j L H u v₀) (hj : 0 < j)
    (hl : r.outer < L) (h₁ : r.inner*r.outer < j^2) (h₂ : j^2 < r.inner*L) :
    Graph.Continuation r j H u v₀ :=
  (D.radialData hj hl h₁ h₂).continuation

end OneWave.Angular
