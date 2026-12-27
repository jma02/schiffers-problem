import OneWaveLocalBranch
import OneWaveRadialTemplate

/-!
# Opening the radial passages by a single incident perturbation

The two fitted walls converge in the sandwich sense. No wall velocity
is needed. Their zero traces force the two quadrature equations, so the
third angular mode has a nonzero variation somewhere on every further
zero circle. The local passage lemma then chooses one amplitude to serve
all of those circles together.
-/

open Set Filter Topology Metric
open scoped Classical
noncomputable section

namespace OneWave.Many
open Observation DiskGeometry Reference Derivative Hankel OneWaveLevel

variable {a b h L β θ : ℝ}

private theorem norm_reference (hh : 0 < h) (L β θ : ℝ)
    {x : ℂ} (hx : h < ‖x‖) (hxL : ‖x‖ ≤ L) :
    ‖total h L (radialBase h L β θ) x‖ = |profile (realH 1) β ‖x‖| := by
  have pos := hh.trans hx
  rw [radialBase,total_eq,reference_total (nonzero 1 hh) (fun _ ht => regular 1 ht)
    (plane_continuous L 0) (fun t _ hz => central_plane t hz) β θ
    (mem_closedBall_zero_iff.mpr hxL) pos,Flux.radialMode,Flux.firstMode,norm_smul,
    Real.norm_eq_abs,abs_div,abs_of_pos pos,div_mul_cancel₀ _ pos.ne']
  rfl

private theorem wall_bounds {p : Regular L} {f : Regular L → Coefficients}
    {K W : Regular L → Set ℂ} (sandwich : Sandwich (𝓝 p) b W)
    (walls : ∀ᶠ v in 𝓝 p, ZeroPairAt h L (f v,v) (K v) (W v))
    {r₀ r : ℝ} (lo : r₀ < b) (hi : b < r) :
    ∀ᶠ v in 𝓝 p, ∃ w : SiteWalls h L (f v) v, closedBall (0:ℂ) r₀ ⊆ w.W ∧
      w.W ⊆ closedBall 0 r := by
  filter_upwards [walls,sandwich _ (sub_pos.mpr lo),sandwich _ (sub_pos.mpr hi)]
    with v pair lower upper
  obtain ⟨nest,core,zk,zw,small,clear⟩ := pair
  refine ⟨⟨K v,W v,nest,core,zk,zw,small,clear⟩,?_,?_⟩
  · exact (closedBall_subset_closedBall (by linarith : r₀ ≤ b-(b-r₀))).trans
      (lower.1.trans interior_subset)
  · exact upper.2.trans ((ball_subset_ball (by linarith : b+(r-b) ≤ r)).trans ball_subset_closedBall)

theorem branch_from_template (q : ℕ) {ε : ℝ} (he : 0 < ε) (T : RadialTemplate θ) :
    Nonempty (LocalBranch q θ ε) := by
  let E := all_series_radiate.central T.h T.h_pos T.h_le_one
  let p := target (plane T.L 0) T.β θ
  let c := firstOutgoing H T.h T.β
  let D := T.equations
  obtain ⟨f,base,hf,root,_,_⟩ := Return.implicit_refit (c:=c) (p:=p)
    D.zero D.smooth D.strictDeriv D.bijective
  let Q (v : Regular T.L) := (f v,v)
  have tend : Tendsto Q (𝓝 p) (𝓝 (radialBase T.h T.L T.β θ)) := by
    have eq : Q p = radialBase T.h T.L T.β θ := Prod.ext base rfl
    rw [←eq]
    exact (hf.continuousAt.prodMk continuousAt_id).tendsto
  have walls : ∀ᶠ v in 𝓝 p, ZeroPairAt T.h T.L (Q v) (D.K (Q v)) (D.W (Q v)) := by
    filter_upwards [root,tend.eventually D.walls] with v hv hw using hw hv
  have inner : Sandwich (𝓝 p) T.a (D.K ∘ Q) :=
    fun η hη => tend.eventually (D.innerSandwich η hη)
  have outer : Sandwich (𝓝 p) T.b (D.W ∘ Q) :=
    fun η hη => tend.eventually (D.outerSandwich η hη)
  have analytic : AnalyticOnNhd ℝ (profile (realH 1) T.β) (Ioi 0) :=
    fun t ht => profile_analytic (real_analytic 1 ht) T.β
  refine localBranch_of_radial q θ T.β T.h_pos T.h_le_one (T.h_lt_a.trans T.a_lt_b)
    T.b_lt_L T.b_lt_four he analytic T.nonzero_L f hf ?_ ?_ ?_ ?_
  · intro r₀ low r high
    exact wall_bounds (K:=D.K ∘ Q) (f:=f) outer walls low.2 high.1
  · intro x hx hxL
    change ‖total T.h T.L (f p,p) x‖ = _
    rw [base]
    exact norm_reference T.h_pos T.L T.β θ hx hxL
  · change RealRayReference T.h T.L (f p,p)
    rw [base]
    exact realRayReference_firstOutgoing T.h_pos T.β θ
  · let v (t : ℝ) := p + t • thirdIncident T.L 0 θ
    have path : Tendsto v (𝓝[>] 0) (𝓝 p) := by
      have lim : Tendsto (fun t : ℝ => t) (𝓝[>] 0) (𝓝 0) := nhdsWithin_le_nhds
      simpa only [v,zero_smul,add_zero] using (tendsto_const_nhds (x:=p)).add
        (lim.smul (tendsto_const_nhds (x:=thirdIncident T.L 0 θ)))
    have dh := hf.differentiableAt (by decide)
    let C := fderiv ℝ f p (thirdIncident T.L 0 θ)
    have za : ∀ φ, thirdTraceQuadrature T.h T.a C φ = 0 := by
      apply third_zero_of_reference_wall T.h_pos E T.h_lt_a (T.a_lt_b.trans T.b_lt_L) T.β θ
        dh base (K:=D.K ∘ Q ∘ v) (fun η hη => path.eventually (inner η hη))
      filter_upwards [path.eventually walls] with t pair
      exact ⟨pair.1.inner.compact.isClosed,pair.2.2.1⟩
    have zb : ∀ φ, thirdTraceQuadrature T.h T.b C φ = 0 := by
      apply third_zero_of_reference_wall T.h_pos E (T.h_lt_a.trans T.a_lt_b) T.b_lt_L T.β θ
        dh base (K:=D.W ∘ Q ∘ v) (fun η hη => path.eventually (outer η hη))
      filter_upwards [path.eventually walls] with t pair
      exact ⟨pair.1.outer.compact.isClosed,pair.2.2.2.1⟩
    exact fun z hz hzero => T.third T.h T.h_pos T.h_lt_a.le C za zb z hz.1 hzero

end OneWave.Many
