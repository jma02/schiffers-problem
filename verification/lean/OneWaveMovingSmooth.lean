import OneWaveMoving
import OneWaveGraphSmooth

/-!
# Continuous differentiability of the moving-wall residual

Each wall trace inherits continuous differentiability from the scalar graph
solver. The two Laurent projections, the real mean and the gauge preserve
this regularity in the joint coefficient and parameter variables.
-/

open Set Filter Topology Metric OneWaveLevel
open scoped Classical NNReal
noncomputable section

namespace OneWave.Graph
open Wiener Derivative DiskGeometry

variable {P : Type} [NormedAddCommGroup P] [NormedSpace ℝ P]
  {r : Radii} {a b j : ℝ} {H : ℕ → ℝ → ℂ} {u : Coefficients × P → ℂ → ℂ} {v₀ : Coefficients × P}

open private OneWave.Graph.displacement_small from OneWaveMoving

theorem Continuation.trace_contDiffAt [CompleteSpace P] (m : Continuation r j H u v₀)
    (hj : r.inner < j) (hj' : j < r.outer) {K : Coefficients × P → Set ℂ}
    (hK : Sandwich (𝓝 v₀) j K) :
    ∃ Z : Coefficients × P → A r, Z v₀ = 0 ∧ HasStrictFDerivAt Z (m.imagPart 0) v₀ ∧
      ContDiffAt ℝ 1 Z v₀ ∧
      ∀ᶠ v in 𝓝 v₀, Piece (K v) → 0 ∈ interior (K v) → K v ⊆ ball 0 r.outer →
        (∀ z ∈ frontier (K v), (u v z / z).re = 0) →
        Trace (hi r) (u v) (K v) (coeff r (Z v)) := by
  obtain ⟨c,hc,hd⟩ := m.simple
  obtain ⟨Z,hZ,hZ',hZc,ρ,hρ,hsolve⟩ :=
    solve_and_identify_contDiffAt m.realFamily m.imagFamily m.realZero hc hd m.flat
  obtain ⟨δ,hδ,hphys⟩ := m.physical
  refine ⟨Z,hZ.trans m.imagZero,hZ',hZc,?_⟩
  filter_upwards [hsolve,OneWave.Graph.displacement_small hj hj' (lt_min hδ hρ) hK] with v solve hsmall
  intro reg ho hb hl
  refine ⟨reg,ho,hb,summable_positive _ _,hl,?_⟩
  intro z hz
  obtain ⟨hz',ht⟩ := hsmall z hz
  obtain ⟨h₁,h₂⟩ := hphys z hz' (ht.trans_le (min_le_left ..)) v
  have root : character r z hz' (m.realPart (displacement j z) v) = 0 := by
    rw [character_apply,h₁,hl z hz,Complex.ofReal_zero]
  rw [← eval_eq_laurentValue r z hz']
  exact (solve _ _ (ht.trans_le (min_le_right ..)) root).trans h₂

/-- Construct the residual in the actual signed sequence spaces. -/
theorem make_residual_contDiffAt (m : Continuation r a H u v₀) (n : Continuation r b H u v₀)
    {X Y : Coefficients × P → A r}
    (hx : HasStrictFDerivAt X (m.imagPart 0) v₀) (hy : HasStrictFDerivAt Y (n.imagPart 0) v₀)
    (hxc : ContDiffAt ℝ 1 X v₀) (hyc : ContDiffAt ℝ 1 Y v₀)
    (hx₀ : X v₀ = 0) (hy₀ : Y v₀ = 0) :
    ∃ (F : Coefficients × P → Residual) (L : Coefficients × P →L[ℝ] Residual),
      HasStrictFDerivAt F L v₀ ∧ ContDiffAt ℝ 1 F v₀ ∧ F v₀ = 0 ∧ TraceFormula L H r.inner a b ∧
      ∀ v, Readout (lo r) (coeff r (X v)) (coeff r (Y v)) (F v) := by
  let π := (negativeProjection r).restrictScalars ℝ
  let μ := Complex.reCLM.comp ((coeffL r 0).restrictScalars ℝ)
  let g := (gauge (H 1 r.inner)).comp (ContinuousLinearMap.fst ℝ Coefficients P)
  have hp := (π.hasStrictFDerivAt (x := X v₀)).comp v₀ hx
  have hq := (π.hasStrictFDerivAt (x := Y v₀)).comp v₀ hy
  have hm := (μ.hasStrictFDerivAt (x := X v₀)).comp v₀ hx
  have hg := (g.hasStrictFDerivAt (x:=v₀)).sub_const (g v₀)
  have hf := (hp.prodMk hq).prodMk (hm.prodMk hg)
  refine ⟨_,_,hf,?_,?_,?_,?_⟩
  · exact ((π.contDiff.contDiffAt.comp v₀ hxc).prodMk (π.contDiff.contDiffAt.comp v₀ hyc)).prodMk
      ((μ.contDiff.contDiffAt.comp v₀ hxc).prodMk (g.contDiff.contDiffAt.sub contDiffAt_const))
  · simp [hx₀,hy₀]
  · constructor
    · intro C k
      change negativeProjection r (m.imagPart 0 (C,0)) k = _
      rw [negativeProjection_apply,m.coeff_zero]
    · intro C k
      change negativeProjection r (n.imagPart 0 (C,0)) k = _
      rw [negativeProjection_apply,n.coeff_zero]
    · intro C
      change (coeff r (m.imagPart 0 (C,0)) 0).re = _
      rw [m.coeff_zero]
    · intro C
      rfl
  · intro v
    constructor
    · intro k
      change negativeProjection r (X v) k = _
      rw [negativeProjection_apply,zpow_negSucc]
      rfl
    · intro k
      change negativeProjection r (Y v) k = _
      rw [negativeProjection_apply,zpow_negSucc]
      rfl
    · rfl

/-- Nonzero radial derivative locates each regular wall. The graph
substitution, scalar identification and projections then supply all the
inputs to the return theorem which involve the unknown moving levels. -/
theorem local_equation_contDiffAt [CompleteSpace P] (m : Continuation r a H u v₀)
    (n : Continuation r b H u v₀) {radius L : ℝ} (ha : r.inner < a) (hab : a < b) (hb : b < r.outer)
    (hwalls : WallsWithFlux (𝓝 v₀) radius a b r.outer L (fun v z => (u v z / z).re) u) :
    ∃ (F : Coefficients × P → Residual) (dF : Coefficients × P →L[ℝ] Residual),
      HasStrictFDerivAt F dF v₀ ∧ ContDiffAt ℝ 1 F v₀ ∧ F v₀ = 0 ∧ TraceFormula dF H r.inner a b ∧
      ∃ K W, Sandwich (𝓝 v₀) a K ∧ Sandwich (𝓝 v₀) b W ∧
        ∀ᶠ v in 𝓝 v₀, LocalLevelsAt L radius (lo r) (hi r) (u v) (F v) (K v) (W v) := by
  obtain ⟨K,W,χ,hK,hW,hr,h⟩ := hwalls
  obtain ⟨X,hx₀,hx,hxc,tx⟩ := m.trace_contDiffAt ha (hab.trans hb) hK
  obtain ⟨Y,hy₀,hy,hyc,ty⟩ := n.trace_contDiffAt (ha.trans hab) hb hW
  obtain ⟨F,dF,hf,hfc,hz,form,read⟩ := make_residual_contDiffAt m n hx hy hxc hyc hx₀ hy₀
  refine ⟨F,dF,hf,hfc,hz,form,K,W,hK,hW,?_⟩
  filter_upwards [h,tx,ty] with v hv hxv hyv
  obtain ⟨nest,core,bound,h₁,h₂,C₁,C₂,ne⟩ := hv
  have tk := hxv nest.inner nest.origin (nest.strict.1.trans bound) (fun z hz => (h₁ z hz).1)
  have tw := hyv nest.outer (nest.inside (interior_subset nest.origin)) bound (fun z hz => (h₂ z hz).1)
  exact ⟨_,_,χ,nest,core,tk,tw,read v,hr,C₁,C₂,ne⟩

end OneWave.Graph
