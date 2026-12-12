import WaveForwardDifference
import WaveForwardLimit
import WaveRellichConclusion

/-! # Forward uniqueness for a single obstacle and incident plane wave -/

open Set Filter Topology Metric MeasureTheory InnerProductSpace
open scoped ComplexConjugate
noncomputable section

namespace Schiffer.Wave

open Schiffer.Forward

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  {p q : Wave E} {D : Set E} {u v : E → ℂ}

/-- The values assigned to the pattern off the unit sphere are immaterial. -/
theorem Solves.of_same_data (hu : q.Solves D v) (hk : p.k=q.k) (hd : p.d=q.d)
    (hF : EqOn p.F q.F (sphere 0 1)) : p.Solves D v := by
  have pl : p.plane=q.plane := by ext x : 1; simp [plane,hk,hd]
  have sc : p.scattered v=q.scattered v := by funext x; exact congrArg (v x - ·) (congrFun pl x)
  refine ⟨hu.continuous,hu.zero,hu.analytic,hk.symm ▸ hu.pde,?_,?_,?_⟩
  · rw [sc]; exact hu.far.decay
  · apply hu.far.outgoing.congr
    intro x
    simp only [sommerfeld,hk,sc]
  · apply hu.far.pattern.congr'
    filter_upwards [(isCompact_singleton (x:=(0:E))).compl_mem_cocompact] with x hx
    have hn : ‖x‖≠0 := norm_ne_zero_iff.mpr (show x≠0 from hx)
    have hs : direction x ∈ sphere (0:E) 1 := by simp [direction,norm_smul,hn]
    simp only [farError,sc,hk,hF hs]

/-- A fixed scatterer and incident plane determine the complete far pattern
on the unit sphere. Only the outgoing condition and the defining far
expansions of the two fields enter the limit of the Green flux. -/
theorem Solves.forward_pattern (hD : Solid D) (hu : p.Solves D u) (hv : q.Solves D v)
    (hk : p.k=q.k) (hd : p.d=q.d) : EqOn p.F q.F (sphere 0 1) := by
  letI : MeasurableSpace E := borel E
  letI : BorelSpace E := ⟨rfl⟩
  let μ : Measure E := Measure.addHaar
  letI : μ.IsAddHaarMeasure := by dsimp [μ]; infer_instance
  let f := u-v
  let A (r : ℝ) (x : E) := phase p.k (r • x)*amplitude f r x
  let V (r : ℝ) (x : E) := phase p.k (r • x)*(velocity f r x-Complex.I*p.k*amplitude f r x)
  let F (x : E) := p.F (direction x) - q.F (direction x)
  have ha : TendstoUniformlyOn A F atTop (shell E) := observed hk hd hu.far hv.far
  have hv' : TendstoUniformlyOn V (fun _ ↦ 0) atTop (shell E) := radiated hk hd hD.compact hu hv
  have an : AnalyticOnNhd ℝ f Dᶜ := hu.analytic.sub hv.analytic
  have sm : ContDiffOn ℝ 1 f Dᶜ := fun z hz ↦ (an z hz).contDiffAt.contDiffWithinAt
  have op := hD.compact.isClosed.isOpen_compl
  have eventual : ∀ᶠ r : ℝ in atTop, 0<r ∧ MapsTo (r • ·) (shell E) Dᶜ :=
    (eventually_gt_atTop 0).and (compact_shell hD.compact.compl_mem_cocompact)
  have hcont {r : ℝ} (hr : 0<r) (hs : MapsTo (r • ·) (shell E) Dᶜ) :
      ContinuousOn (A r) (shell E) ∧ ContinuousOn (V r) (shell E) := by
    have c : Continuous (fun x : E ↦ r • x) := continuous_const.smul continuous_id
    have s : ContinuousOn (fun x : E ↦ spreading (r • x)) (shell E) := by
      intro x hx
      apply ((continuous_norm.comp c).continuousAt.rpow_const ?_).continuousWithinAt
      exact Or.inl (by change ‖r • x‖ ≠ 0; rw [norm_smul]; exact mul_ne_zero (norm_ne_zero_iff.mpr hr.ne') (zero_lt_one.trans_le hx.1).ne')
    have dir : ContinuousOn (fun x : E ↦ direction (r • x)) (shell E) := by
      simp_rw [direction_scale hr]
      unfold direction
      exact ((continuous_norm.continuousOn (s:=shell E)).inv₀ (fun x hx ↦ (zero_lt_one.trans_le hx.1).ne')).smul continuousOn_id
    have ac : ContinuousOn (amplitude f r) (shell E) := s.smul (sm.continuousOn.comp c.continuousOn hs)
    have vc : ContinuousOn (velocity f r) (shell E) := s.smul
      (((sm.continuousOn_fderiv_of_isOpen op le_rfl).comp c.continuousOn hs).clm_apply dir)
    have pc := ((phase_continuous p.k).comp c).continuousOn (s:=shell E)
    exact ⟨pc.mul ac,pc.mul (vc.sub (continuousOn_const.mul ac))⟩
  have greens : ∀ᶠ r : ℝ in atTop, (∫ x in shell E,
      density x*(conj (A r x)*(V r x+Complex.I*p.k*A r x)).im ∂μ)=0 := by
    filter_upwards [eventual] with r hr
    refine Eq.trans (integral_congr_ae ?_) (scaled_green μ (projected hk hD hu hv Complex.reCLM)
      (projected hk hD hu hv Complex.imCLM) an.differentiableOn hr.1 hr.2)
    filter_upwards with x
    let c := phase p.k (r • x)
    have unit : conj c*c=1 := by rw [← Complex.normSq_eq_conj_mul_self,Complex.normSq_eq_norm_sq,phase_norm]; norm_num
    have e : conj (A r x)*(V r x+Complex.I*p.k*A r x)=conj (amplitude f r x)*velocity f r x := by
      change conj (c*_)*(c*(_-_)+_* (c*_)) = _
      rw [map_mul]
      linear_combination (conj (amplitude f r x)*velocity f r x)*unit
    rw [e]
  have hz := zero_of_flux μ p.positive ha hv' (eventual.mono fun _ h ↦ (hcont h.1 h.2).1)
    (eventual.mono fun _ h ↦ (hcont h.1 h.2).2) greens
  intro ω hω
  have normω : ‖ω‖=1 := mem_sphere_zero_iff_norm.mp hω
  have normx : ‖(3/2:ℝ) • ω‖=(3/2:ℝ) := by rw [norm_smul,normω,mul_one,Real.norm_of_nonneg (by norm_num)]
  have eq := hz ((3/2:ℝ) • ω) (by rw [normx]; norm_num) (by rw [normx]; norm_num)
  change p.F (direction ((3/2:ℝ) • ω))-q.F (direction ((3/2:ℝ) • ω))=0 at eq
  rw [direction_scale (by norm_num : (0:ℝ)<3/2)] at eq
  simpa [direction,normω,sub_eq_zero] using eq

/-- Forward uniqueness for both the total field and its observed far pattern,
allowing arbitrary extensions of far data away from the observation sphere. -/
theorem Solves.forward_unique (hn : 2 ≤ Module.finrank ℝ E) (hD : Solid D)
    (hu : p.Solves D u) (hv : q.Solves D v) (hk : p.k=q.k) (hd : p.d=q.d) :
    u=v ∧ EqOn p.F q.F (sphere 0 1) := by
  have hF := Solves.forward_pattern hD hu hv hk hd
  have hv' := hv.of_same_data hk hd hF
  have eq := p.rellich hn D D u v hD hD hu hv'
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0<Module.finrank ℝ E)
  obtain ⟨K,hK,h⟩ := mem_cocompact.mp eq
  obtain ⟨x,hx⟩ := nonempty_compl.mpr (hK.union hD.compact).ne_univ
  have he : u =ᶠ[𝓝 x] v := by
    filter_upwards [(hK.union hD.compact).isClosed.isOpen_compl.mem_nhds hx] with y hy using h (fun hy' ↦ hy (Or.inl hy'))
  have agree := hu.analytic.eqOn_of_preconnected_of_eventuallyEq hv.analytic hD.exterior
    (show x ∈ Dᶜ from fun hx' ↦ hx (Or.inr hx')) he
  refine ⟨funext fun z ↦ ?_,hF⟩
  by_cases hz : z ∈ D
  · rw [hu.zero z hz,hv.zero z hz]
  · exact agree hz

end Schiffer.Wave
