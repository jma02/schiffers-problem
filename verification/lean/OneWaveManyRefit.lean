import OneWaveManyFeedback
import OneWaveRefit

/-!
# A joint solution branch for finite arrays with linear feedback

The derivative with respect to the coefficients at zero feedback acts
independently at the sites. Its bijectivity yields one local solution map in
both the background and the return operator.
-/

namespace OneWave.Many

open Set Filter Topology
open ContinuousLinearMap

variable {X P Y : Type*}
  [NormedAddCommGroup X] [NormedSpace ℝ X] [CompleteSpace X]
  [NormedAddCommGroup P] [NormedSpace ℝ P] [CompleteSpace P]
  [NormedAddCommGroup Y] [NormedSpace ℝ Y] [CompleteSpace Y]

/-- A single C¹ branch refits all coefficients for nearby backgrounds and
feedback operators. The same radius keeps all site data in the prescribed
neighborhood and the residual vanishes at every site. -/
theorem many_feedback_contDiffAt (q : ℕ) {F : X × P → Y} {dF : X × P →L[ℝ] Y}
    {c : X} {p : P} (hf : HasStrictFDerivAt F dF (c,p)) (hz : F (c,p) = 0)
    (hc : ContDiffAt ℝ 1 F (c,p)) (hbij : Function.Bijective (fun x => dF (x,0)))
    {U : Set (X × P)} (hU : U ∈ 𝓝 (c,p)) :
    ∃ x : (Fin q → P) × ((Fin q → X) →L[ℝ] (Fin q → P)) → (Fin q → X),
      x ((fun _ => p),0) = (fun _ => c) ∧
      ∃ δ > 0, ∀ (b : Fin q → P) (T : (Fin q → X) →L[ℝ] (Fin q → P)),
        ‖b - (fun _ => p)‖ < δ → ‖T‖ < δ → ContDiffAt ℝ 1 x (b,T) ∧
          ∀ i, (x (b,T) i,b i + T (x (b,T)) i) ∈ U ∧
            F (x (b,T) i,b i + T (x (b,T)) i) = 0 := by
  let base : (Fin q → X) × (Fin q → P) := (fun _ => c,fun _ => p)
  let a : (Fin q → P) × ((Fin q → X) →L[ℝ] (Fin q → P)) := (base.2,0)
  let coord (i : Fin q) : (Fin q → X) × (Fin q → P) →L[ℝ] X × P :=
    ((proj i).comp (fst ℝ _ _)).prod ((proj i).comp (snd ℝ _ _))
  let G (z : (Fin q → X) × (Fin q → P)) := fun i => F (coord i z)
  let D := pi fun i => dF.comp (coord i)
  have hG : HasStrictFDerivAt G D base :=
    hasStrictFDerivAt_pi.mpr fun i => hf.comp base (coord i).hasStrictFDerivAt
  have hGc : ContDiffAt ℝ 1 G base :=
    contDiffAt_pi.mpr fun i => hc.comp base (coord i).contDiff.contDiffAt
  let Φ (z : (Fin q → X) × (Fin q → P) × ((Fin q → X) →L[ℝ] (Fin q → P))) :=
    (z.1, z.2.1 + z.2.2 z.1)
  have hbase : Φ (base.1,a) = base := by simp [Φ,a]
  have hid := hasStrictFDerivAt_id (𝕜:=ℝ) (base.1,a)
  have hΦ := hid.fst.prodMk (hid.snd.fst.add (hid.snd.snd.clm_apply hid.fst))
  have hΦc : ContDiff ℝ 1 Φ := contDiff_fst.prodMk
    (contDiff_snd.fst.add (contDiff_snd.snd.clm_apply contDiff_fst))
  rw [← hbase] at hG hGc
  let E := fderiv ℝ Φ (base.1,a)
  have hΦ' : HasStrictFDerivAt Φ E (base.1,a) := hΦc.contDiffAt.hasStrictFDerivAt (by decide)
  have hres := hG.comp (f:=Φ) (base.1,a) hΦ'
  have hresc := hGc.comp (base.1,a) hΦc.contDiffAt
  have hzero : (G ∘ Φ) (base.1,a) = 0 := by
    rw [Function.comp_apply,hbase]
    exact funext fun _ => hz
  have hD : ∀ x : Fin q → X, ∀ i, (D.comp E) (x,(0 : (Fin q → P) ×
      ((Fin q → X) →L[ℝ] (Fin q → P)))) i = dF (x i,0) := by
    intro x i
    have hder : HasFDerivAt Φ _ (base.1,a) := hΦ.hasFDerivAt
    dsimp only [E]
    rw [hder.fderiv]
    change dF (x i,(0 + ((0 : (Fin q → X) →L[ℝ] (Fin q → P)) x +
      (0 : (Fin q → X) →L[ℝ] (Fin q → P)) base.1)) i) = dF (x i,0)
    simp
  have hbij' : Function.Bijective (fun x => (D.comp E) (x,(0 : (Fin q → P) ×
      ((Fin q → X) →L[ℝ] (Fin q → P))))) := by
    constructor
    · intro x y he
      ext i
      exact hbij.1 ((hD x i).symm.trans ((congrFun he i).trans (hD y i)))
    · intro y
      choose x hx using fun i => hbij.2 (y i)
      exact ⟨x,funext fun i => (hD x i).trans (hx i)⟩
  obtain ⟨x,hx₀,hxc,hroot,_,_⟩ := Return.implicit_refit hzero hresc hres hbij'
  have hW : ∀ᶠ z in 𝓝 base, ∀ i, coord i z ∈ U :=
    eventually_all.mpr fun i => (coord i).continuous.continuousAt hU
  have harg : Tendsto (fun s => Φ (x s,s)) (𝓝 a) (𝓝 base) := by
    have h := hΦc.continuous.continuousAt.comp (x:=a) (hxc.continuousAt.prodMk continuousAt_id)
    simpa [Function.comp_def,hx₀,hbase] using h.tendsto
  obtain ⟨δ,hδ,hball⟩ := Metric.eventually_nhds_iff.mp
    ((hxc.eventually (by decide)).and (hroot.and (harg hW)))
  refine ⟨x,hx₀,δ,hδ,fun b T hb hT => ?_⟩
  have hnear : dist (b,T) a < δ := by
    rw [Prod.dist_eq, max_lt_iff, dist_eq_norm, dist_zero_right]
    exact ⟨hb,hT⟩
  obtain ⟨hC,hz',hu⟩ := hball hnear
  exact ⟨hC,fun i => ⟨hu i,congrFun hz' i⟩⟩

end OneWave.Many
