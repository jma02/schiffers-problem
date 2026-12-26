import OneWaveContinuation
import OneWavePhysical
import OneWaveLevelPhysical

/-!
# Solving for two physical levels and both Laurent projections

Each continuation is attached to a prescribed reference radius. The same
parameter v changes the two graphs. Negative Fourier coefficients, the real
constant on the inner wall and a gauge define the residual used in the
finite-array return argument. Its derivative and its physical readout are
proved here.
-/

open Set Filter Topology Metric OneWaveLevel
open scoped Classical NNReal
noncomputable section

namespace OneWave.Graph
open Wiener Derivative DiskGeometry

variable {P : Type} [NormedAddCommGroup P] [NormedSpace ℝ P]
  {r : Radii} {a b j : ℝ} {H : ℕ → ℝ → ℂ} {u : Coefficients × P → ℂ → ℂ} {v₀ : Coefficients × P}

def lo (r : Radii) : ℝ≥0 := ⟨r.inner,r.positive.le⟩
def hi (r : Radii) : ℝ≥0 := ⟨r.outer,(r.positive.trans r.lt_outer).le⟩

omit [NormedSpace ℝ P] in
private theorem displacement_small (hj : r.inner < j) (hj' : j < r.outer)
    {ε : ℝ} (he : 0 < ε) {K : Coefficients × P → Set ℂ}
    (hK : Sandwich (𝓝 v₀) j K) :
    ∀ᶠ v in 𝓝 v₀, ∀ z ∈ frontier (K v), (r.inner ≤ ‖z‖ ∧ ‖z‖ ≤ r.outer) ∧
      ‖displacement j z‖ < ε := by
  let d (t : ℝ) := ((t^2 / j^2 - 1 : ℝ):ℂ)
  have hd : Continuous d := by unfold d; fun_prop
  have hj0 := r.positive.trans hj
  have hsmall : ∀ᶠ t in 𝓝 j, ‖d t‖ < ε :=
    hd.norm.continuousAt.eventually (gt_mem_nhds (by simp [d,hj0.ne',he]))
  obtain ⟨δ,hδ,hs⟩ := Metric.mem_nhds_iff.mp (inter_mem (Ioo_mem_nhds hj hj') hsmall)
  filter_upwards [hK.frontier (half_pos hδ)] with v hv z hz
  have hmem : ‖z‖ ∈ ball j δ := by
    rw [mem_ball,Real.dist_eq,abs_lt]
    constructor <;> linarith [(hv z hz).1,(hv z hz).2]
  exact ⟨⟨(hs hmem).1.1.le,(hs hmem).1.2.le⟩,(hs hmem).2⟩

theorem Continuation.trace [CompleteSpace P] (m : Continuation r j H u v₀)
    (hj : r.inner < j) (hj' : j < r.outer) {K : Coefficients × P → Set ℂ}
    (hK : Sandwich (𝓝 v₀) j K) :
    ∃ Z : Coefficients × P → A r, Z v₀ = 0 ∧ HasStrictFDerivAt Z (m.imagPart 0) v₀ ∧
      ∀ᶠ v in 𝓝 v₀, Piece (K v) → 0 ∈ interior (K v) → K v ⊆ ball 0 r.outer →
        (∀ z ∈ frontier (K v), (u v z / z).re = 0) →
        Trace (hi r) (u v) (K v) (coeff r (Z v)) := by
  obtain ⟨c,hc,hd⟩ := m.simple
  obtain ⟨Z,hZ,hZ',ρ,hρ,hsolve⟩ :=
    solve_and_identify m.realFamily m.imagFamily m.realZero hc hd m.flat
  obtain ⟨δ,hδ,hphys⟩ := m.physical
  refine ⟨Z,hZ.trans m.imagZero,hZ',?_⟩
  filter_upwards [hsolve,displacement_small hj hj' (lt_min hδ hρ) hK] with v solve hsmall
  intro reg ho hb hl
  refine ⟨reg,ho,hb,summable_positive _ _,hl,?_⟩
  intro z hz
  obtain ⟨hz',ht⟩ := hsmall z hz
  obtain ⟨h₁,h₂⟩ := hphys z hz' (ht.trans_le (min_le_left ..)) v
  have root : character r z hz' (m.realPart (displacement j z) v) = 0 := by
    rw [character_apply,h₁,hl z hz,Complex.ofReal_zero]
  rw [← eval_eq_laurentValue r z hz']
  exact (solve _ _ (ht.trans_le (min_le_right ..)) root).trans h₂

/-- The exceptional order is centered at the reference coefficient.
This adds one scalar equation to the real projection equations. -/
def gauge (w : ℂ) : Coefficients →L[ℝ] ℝ :=
  LinearMap.mkContinuous (f := {
    toFun := fun x : Coefficients => (x 1 / w).im
    map_add' := by intro x y; change ( (x 1+y 1)/w ).im = _; rw [add_div,Complex.add_im]
    map_smul' := by
      intro t x
      change ((t • x 1)/w).im = t • (x 1/w).im
      rw [smul_div_assoc,Complex.smul_im] }) ‖w‖⁻¹ (by
    intro x
    rw [Real.norm_eq_abs]
    apply (Complex.abs_im_le_norm _).trans
    rw [norm_div,div_eq_inv_mul]
    exact mul_le_mul_of_nonneg_left (lp.norm_apply_le_norm (by norm_num) x 1) (by positivity))

/-- Construct the residual in the actual signed sequence spaces. -/
theorem make_residual (m : Continuation r a H u v₀) (n : Continuation r b H u v₀)
    {X Y : Coefficients × P → A r}
    (hx : HasStrictFDerivAt X (m.imagPart 0) v₀) (hy : HasStrictFDerivAt Y (n.imagPart 0) v₀)
    (hx₀ : X v₀ = 0) (hy₀ : Y v₀ = 0) :
    ∃ (F : Coefficients × P → Residual) (L : Coefficients × P →L[ℝ] Residual),
      HasStrictFDerivAt F L v₀ ∧ F v₀ = 0 ∧ TraceFormula L H r.inner a b ∧
      ∀ v, Readout (lo r) (coeff r (X v)) (coeff r (Y v)) (F v) := by
  let π := (negativeProjection r).restrictScalars ℝ
  let μ := Complex.reCLM.comp ((coeffL r 0).restrictScalars ℝ)
  let g := (gauge (H 1 r.inner)).comp (ContinuousLinearMap.fst ℝ Coefficients P)
  have hp := (π.hasStrictFDerivAt (x := X v₀)).comp v₀ hx
  have hq := (π.hasStrictFDerivAt (x := Y v₀)).comp v₀ hy
  have hm := (μ.hasStrictFDerivAt (x := X v₀)).comp v₀ hx
  have hg := (g.hasStrictFDerivAt (x:=v₀)).sub_const (g v₀)
  have hf := (hp.prodMk hq).prodMk (hm.prodMk hg)
  refine ⟨_,_,hf,?_,?_,?_⟩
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
theorem local_equation [CompleteSpace P] (m : Continuation r a H u v₀)
    (n : Continuation r b H u v₀) {radius L : ℝ} (ha : r.inner < a) (hab : a < b) (hb : b < r.outer)
    (hwalls : WallsWithFlux (𝓝 v₀) radius a b r.outer L (fun v z => (u v z / z).re) u) :
    ∃ (F : Coefficients × P → Residual) (dF : Coefficients × P →L[ℝ] Residual),
      HasStrictFDerivAt F dF v₀ ∧ F v₀ = 0 ∧ TraceFormula dF H r.inner a b ∧
      ∃ K W, Sandwich (𝓝 v₀) a K ∧ Sandwich (𝓝 v₀) b W ∧
        ∀ᶠ v in 𝓝 v₀, LocalLevelsAt L radius (lo r) (hi r) (u v) (F v) (K v) (W v) := by
  obtain ⟨K,W,χ,hK,hW,hr,h⟩ := hwalls
  obtain ⟨X,hx₀,hx,tx⟩ := m.trace ha (hab.trans hb) hK
  obtain ⟨Y,hy₀,hy,ty⟩ := n.trace (ha.trans hab) hb hW
  obtain ⟨F,dF,hf,hz,form,read⟩ := make_residual m n hx hy hx₀ hy₀
  refine ⟨F,dF,hf,hz,form,K,W,hK,hW,?_⟩
  filter_upwards [h,tx,ty] with v hv hxv hyv
  obtain ⟨nest,core,bound,h₁,h₂,C₁,C₂,ne⟩ := hv
  have tk := hxv nest.inner nest.origin (nest.strict.1.trans bound) (fun z hz => (h₁ z hz).1)
  have tw := hyv nest.outer (nest.inside (interior_subset nest.origin)) bound (fun z hz => (h₂ z hz).1)
  exact ⟨_,_,χ,nest,core,tk,tw,read v,hr,C₁,C₂,ne⟩

/-- The reference is the first angular mode of a real radial solution.
Only fixed-radius continuation data, the radial ODE, and interior
convergence of the input fields are needed for the moving equations. -/
theorem from_reference [CompleteSpace P] (m : Continuation r a H u v₀)
    (n : Continuation r b H u v₀) {radius L : ℝ} (hinner : r.inner < a)
    (hr : 0 < radius) (hra : radius < a) (hab : a < b) (hb : b < r.outer) (hL : r.outer ≤ L)
    {Z : ℝ → ℝ} (hZ : ∀ t > 0, AnalyticAt ℝ Z t)
    (hode : ∀ t ∈ Ioo a b, t^2*deriv (deriv Z) t+t*deriv Z t+(t^2-1)*Z t=0)
    (hZa : Z a=0) (hZb : Z b=0) (hda : deriv Z a≠0) (hdb : deriv Z b≠0)
    (hu : ∀ v, AnalyticOnNhd ℝ (u v) (Flux.band a b))
    (hC : C2ZeroOn (𝓝 v₀) (Flux.band a b) (fun v z => u v z-Flux.radialMode (Flux.firstMode Z) z)) :
    ∃ (F : Coefficients × P → Residual) (dF : Coefficients × P →L[ℝ] Residual),
      HasStrictFDerivAt F dF v₀ ∧ F v₀ = 0 ∧ TraceFormula dF H r.inner a b ∧
      ∀ᶠ v in 𝓝 v₀, LocalLevels L radius (lo r) (hi r) (u v) (F v) := by
  obtain ⟨F,dF,hf,hz,form,K,W,_,_,lev⟩ := local_equation m n hinner hab hb
    (nested_flux hr hra hab hb hL hZ hode hZa hZb hda hdb hu hC)
  exact ⟨F,dF,hf,hz,form,lev.mono fun v hv => ⟨K v,W v,hv⟩⟩

end OneWave.Graph
