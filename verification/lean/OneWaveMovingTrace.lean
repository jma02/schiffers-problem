import OneWaveThirdTarget
import OneWaveUniformRefit
import OneWaveShellStable

/-! # Moving zeros and the physical third-mode variation -/

open Set Filter Metric Topology AddCircle
noncomputable section

namespace OneWave.Observation
open Derivative DiskGeometry
attribute [local instance] Regular.period_positive

/-- The region on which both fields have a continuous spatial evaluation,
including the boundary of the regular-input disk. -/
def traceWindow (h L : ℝ) : Set ℂ := {z | h < ‖z‖ ∧ ‖z‖ ≤ L}

private theorem total_continuousOn_window {h L : ℝ} (E : Emitter h)
    (v : Coefficients × Regular L) : ContinuousOn (total h L v) (traceWindow h L) :=
  (v.2.continuousOn_value.mono (fun _ hz => mem_closedBall_zero_iff.mpr hz.2)).add
    ((E v.1).analytic.continuousOn.mono (fun _ hz => by
      simpa only [mem_compl_iff,mem_closedBall_zero_iff,not_le] using hz.1))

/-- Parameter convergence gives uniform convergence of the physical total on
the whole observation window, up to its outer boundary. -/
theorem total_uniform_on_window {h L : ℝ} (hh : 0 < h) (E : Emitter h)
    {ι : Type*} {l : Filter ι} {c : ι → Coefficients × Regular L} {v : Coefficients × Regular L}
    (hc : Tendsto c l (𝓝 v)) :
    TendstoUniformlyOn (fun i => total h L (c i)) (total h L v) l (traceWindow h L) := by
  have lin : LinearAt (traceWindow h L) (total h L) := fun z hz => total_linear hh L z hz.1.le
  apply lin.tendstoUniformlyOn _ hc
  intro w
  obtain ⟨B,hB⟩ := (E w.1).bounded_on_exterior
  refine ⟨‖w.2‖ + B,fun z hz => (norm_add_le ..).trans (add_le_add (Regular.norm_value_le ..)
    (hB z (subset_closure ?_)))⟩
  simpa only [mem_compl_iff,mem_closedBall_zero_iff,not_le] using hz.1

private theorem total_window_joint {h L : ℝ} (hh : 0 < h) (E : Emitter h) :
    Continuous (fun x : (Coefficients × Regular L) × traceWindow h L => total h L x.1 x.2) := by
  apply continuous_iff_continuousAt.mpr
  intro x
  apply (total_uniform_on_window hh E (continuous_fst.tendsto x)).tendsto_comp
    (total_continuousOn_window E x.1 _ x.2.property)
  exact tendsto_nhdsWithin_iff.mpr ⟨(continuous_subtype_val.comp continuous_snd).tendsto _,
    Eventually.of_forall fun w => w.2.property⟩

/-- A real radial reference profile has zero dephased imaginary trace at
every radius, including the boundary of the observation disk. -/
def RealRayReference (h L : ℝ) (v : Coefficients × Regular L) : Prop :=
  ∀ s : ℝ, h < s → s ≤ L → ∀ θ : Regular.Angular,
    (fourier (-1) θ * total h L v (Regular.polar s θ)).im = 0

theorem realRayReference_firstOutgoing {h L : ℝ} (hh : 0 < h) (β a : ℝ) :
    RealRayReference h L (Reference.firstOutgoing Hankel.H h β,Reference.target (plane L 0) β a) := by
  intro s hs hsL θ
  have pos := hh.trans hs
  have hn : ‖Regular.polar s θ‖ = s := (Regular.norm_polar s θ).trans (abs_of_pos pos)
  rw [total_eq,Reference.reference_total (Hankel.nonzero 1 hh) (fun _ h => Hankel.regular 1 h)
    (plane_continuous L 0) (fun t _ hz => central_plane t hz) β a
    (mem_closedBall_zero_iff.mpr (hn.le.trans hsL)) (hn.symm ▸ pos)]
  have hid : fourier (-1) θ * fourier 1 θ = 1 := by rw [← fourier_add]; exact fourier_zero
  simp only [Flux.radialMode,Regular.polar,Complex.real_smul]
  rw [show ∀ (u : ℝ), fourier (-1) θ * ((u:ℂ) * ((s:ℂ) * fourier 1 θ)) =
      ((u*s:ℝ):ℂ) from fun u => by push_cast; linear_combination (u:ℂ)*(s:ℂ)*hid]
  rfl

private theorem window_quadrature_joint {h L : ℝ} (hh : 0 < h) (E : Emitter h)
    (θ : Regular.Angular) :
    Continuous (fun w : (Coefficients × Regular L) × traceWindow h L =>
      (fourier (-1) θ * total h L w.1 w.2).im) := by
  have h := (continuous_const (y:=fourier (-1) θ)).mul (total_window_joint (L:=L) hh E)
  exact Complex.continuous_im.comp h

/-- The fitted state along a positive-third-mode perturbation. -/
def thirdRefittedState {L : ℝ} (a : ℝ) (p : Regular L) (f : Regular L → Coefficients)
    (t : ℝ) : Coefficients × Regular L :=
  (f (p+t • thirdIncident L 0 a),p+t • thirdIncident L 0 a)

private def rotatedTrace {L : ℝ} (h : ℝ) (v : Coefficients × Regular L)
    (θ : Regular.Angular) (s : ℝ) := (fourier (-1) θ * total h L v (Regular.polar s θ)).im

private theorem ray_nonzero_near {h L r : ℝ} (hh : 0 < h) (E : Emitter h)
    (hr : h < r) (hrL : r ≤ L) (θ : Regular.Angular) (v : Coefficients × Regular L)
    (hne : rotatedTrace h v θ r ≠ 0) :
    ∃ l u : ℝ, h < l ∧ l < r ∧ r ≤ u ∧ u ≤ L ∧ (r < L → r < u) ∧
      ∃ U ∈ 𝓝 v, IsOpen U ∧ ∀ w ∈ U, ∀ s ∈ Icc l u, rotatedTrace h w θ s ≠ 0 := by
  let k := (h+r)/2
  have hk : h < k := by dsimp [k]; linarith
  have hkr : k < r := by dsimp [k]; linarith
  have ray (s : ℝ) (hs : h < s) (hsL : s ≤ L) : Regular.polar s θ ∈ traceWindow h L := by
    change h < ‖Regular.polar s θ‖ ∧ ‖Regular.polar s θ‖ ≤ L
    rw [Regular.norm_polar,abs_of_pos (hh.trans hs)]
    exact ⟨hs,hsL⟩
  let R : traceWindow h L := ⟨Regular.polar r θ,ray r hr hrL⟩
  let Q (x : (Coefficients × Regular L) × traceWindow h L) :=
    (fourier (-1) θ * total h L x.1 x.2).im
  have hc : ContinuousAt Q (v,R) := (window_quadrature_joint (L:=L) hh E θ).continuousAt
  have hq : Q (v,R) ≠ 0 := hne
  have hn : {x | Q x ≠ 0} ∈ 𝓝 (v,R) := hc.eventually_ne hq
  obtain ⟨U,W,hU,hv,hW,hR,hsub⟩ := mem_nhds_prod_iff'.mp hn
  obtain ⟨δ,hδ,hball⟩ := Metric.mem_nhds_iff.mp (hW.mem_nhds hR)
  let l := max k (r-δ/2)
  let u := min L (r+δ/2)
  refine ⟨l,u,hk.trans_le (le_max_left ..),max_lt hkr (by linarith),le_min hrL (by linarith),
    min_le_left ..,fun hi => lt_min hi (by linarith),U,hU.mem_nhds hv,hU,?_⟩
  intro w hw s hs
  have hks : k ≤ s := (le_max_left ..).trans hs.1
  have hsL : s ≤ L := hs.2.trans (min_le_left ..)
  let S : traceWindow h L := ⟨Regular.polar s θ,ray s (hk.trans_le hks) hsL⟩
  have hdS : dist S R < δ := by
    change dist (Regular.polar s θ) (Regular.polar r θ) < δ
    rw [dist_eq_norm_sub,Regular.polar,Regular.polar,← sub_smul,norm_smul,
      show ‖fourier 1 θ‖ = 1 from Circle.norm_coe _,mul_one,Real.norm_eq_abs]
    rw [abs_lt]
    constructor <;> linarith only [(le_max_right k (r-δ/2)).trans hs.1,
      hs.2.trans (min_le_right L (r+δ/2)),hδ]
  change Q (w,S) ≠ 0
  exact hsub (a:=(w,S)) ⟨hw,hball hdS⟩

private theorem rotatedTrace_scaled_sub {h L s : ℝ} (hh : 0 < h) (hs : h < s)
    (v w : Coefficients × Regular L) (θ : Regular.Angular) (c : ℝ) :
    rotatedTrace h (c • (w-v)) θ s = c * (rotatedTrace h w θ s - rotatedTrace h v θ s) := by
  obtain ⟨A,hA⟩ := total_linear hh L (Regular.polar s θ) (show h ≤ ‖Regular.polar s θ‖ by
    rw [Regular.norm_polar,abs_of_pos (hh.trans hs)]; exact hs.le)
  let B := (Complex.imCLM.comp ((ContinuousLinearMap.mul ℂ ℂ (fourier (-1) θ)).restrictScalars ℝ)).comp A
  have eq (v : Coefficients × Regular L) : B v = rotatedTrace h v θ s :=
    congrArg (fun z : ℂ => (fourier (-1) θ * z).im) (hA v)
  rw [←eq,←eq,←eq,map_smul,map_sub,smul_eq_mul]

/-- A nonzero limiting quadrature excludes physical zeros throughout a fixed
closed ray segment for all sufficiently small positive amplitudes. The exclusion
persists on a neighborhood of each perturbed state in both input coordinates. -/
theorem third_ne_excludes_ray {h L r : ℝ} (hh : 0 < h) (E : Emitter h)
    (hr : h < r) (hrL : r ≤ L) (a : ℝ) (p : Regular L) {f : Regular L → Coefficients}
    (hf : DifferentiableAt ℝ f p) (base : RealRayReference h L (f p,p)) (θ : Regular.Angular)
    (hne : thirdTraceQuadrature h r ((fderiv ℝ f p) (thirdIncident L 0 a)) θ ≠ 0) :
    ∃ l u : ℝ, h < l ∧ l < r ∧ r ≤ u ∧ u ≤ L ∧ (r < L → r < u) ∧
      ∀ᶠ t : ℝ in 𝓝[>] 0, ∀ᶠ w in 𝓝 (thirdRefittedState a p f t),
        ∀ s ∈ Icc l u, total h L w (Regular.polar s θ) ≠ 0 := by
  let d := thirdIncident L 0 a
  let G : Coefficients × Regular L := ((fderiv ℝ f p) d,d)
  have hQ : rotatedTrace h G θ r ≠ 0 := by
    change (fourier (-1) θ * total h L (_,thirdIncident L 0 a) (Regular.polar r θ)).im ≠ 0
    rwa [total_thirdIncident (hh.trans hr) hrL]
  obtain ⟨l,u,hl,lr,ru,uL,hu,U,hU,hopen,hclear⟩ := ray_nonzero_near hh E hr hrL θ G hQ
  have hd : Tendsto (fun t : ℝ => t⁻¹ • (thirdRefittedState a p f t - (f p,p))) (𝓝[>] 0) (𝓝 G) := by
    simpa [thirdRefittedState,G,d] using (hasDerivAt_refitted_thirdIncident a p hf).tendsto_slope_zero_right
  refine ⟨l,u,hl,lr,ru,uL,hu,?_⟩
  filter_upwards [hd hU] with t ht
  have cont : Continuous (fun w : Coefficients × Regular L => t⁻¹ • (w-(f p,p))) :=
    continuous_const.smul (continuous_id.sub continuous_const)
  filter_upwards [cont.continuousAt (hopen.mem_nhds ht)] with w hw
  intro s hs zero
  have hr' := hl.trans_le hs.1
  apply hclear _ hw s hs
  rw [rotatedTrace_scaled_sub hh hr',rotatedTrace,rotatedTrace,base s hr' (hs.2.trans uL) θ,
    zero,mul_zero,Complex.zero_im,sub_self,mul_zero]

open private OneWaveLevel.ray_hits_wall from OneWaveShellStable

/-- Closed zero walls trapped between disks of radii converging to r supply
a moving zero on each fixed ray. -/
theorem ray_zeros_of_sandwich {ι : Type*} {l : Filter ι} {r : ℝ} (hr : 0 < r)
    {K : ι → Set ℂ} {u : ι → ℂ → ℂ} (sandwich : OneWaveLevel.Sandwich l r K)
    (walls : ∀ᶠ i in l, IsClosed (K i) ∧ ∀ z ∈ frontier (K i), u i z = 0) :
    ∀ θ : Regular.Angular, ∀ ε > 0, ∀ᶠ i in l,
      ∃ s : ℝ, |s-r| < ε ∧ u i (Regular.polar s θ) = 0 := by
  intro θ ε hε
  let d := min (r/2) (ε/2)
  have hd : 0 < d := lt_min (half_pos hr) (half_pos hε)
  have hl : 0 ≤ r-d := by dsimp [d]; linarith only [min_le_left (r/2) (ε/2),hr]
  have hu : 0 ≤ r+d := by positivity
  have de : d < ε := (min_le_right ..).trans_lt (by linarith)
  filter_upwards [sandwich d hd,walls] with i hK hwall
  have hinner := hK.1 (show Regular.polar (r-d) θ ∈ closedBall 0 (r-d) by
    rw [mem_closedBall_zero_iff,Regular.norm_polar,abs_of_nonneg hl])
  have houter : Regular.polar (r+d) θ ∉ K i := by
    intro hz
    have him := mem_ball_zero_iff.mp (hK.2 hz)
    rwa [Regular.norm_polar,abs_of_nonneg hu,lt_self_iff_false] at him
  obtain ⟨s,hs,hmem⟩ := OneWaveLevel.ray_hits_wall hwall.1 (by linarith : r-d ≤ r+d) hinner houter
  exact ⟨s,abs_lt.mpr ⟨by linarith only [hs.1,de],by linarith only [hs.2,de]⟩,hwall.2 _ hmem⟩

/-- A moving zero in every sufficiently small radial neighborhood forces
the limiting third quadrature to vanish. No rate of radial motion is used. -/
theorem third_zero_of_moving_zeros {h L r : ℝ} (hh : 0 < h) (E : Emitter h)
    (hr : h < r) (hrL : r < L) (a : ℝ) (p : Regular L) {f : Regular L → Coefficients}
    (hf : DifferentiableAt ℝ f p) (base : RealRayReference h L (f p,p))
    (walls : ∀ θ : Regular.Angular, ∀ ε > 0, ∀ᶠ t : ℝ in 𝓝[>] 0,
      ∃ s : ℝ, |s-r| < ε ∧ total h L (thirdRefittedState a p f t) (Regular.polar s θ) = 0) :
    ∀ θ, thirdTraceQuadrature h r ((fderiv ℝ f p) (thirdIncident L 0 a)) θ = 0 := by
  intro θ
  by_contra hn
  obtain ⟨l,u,_,hl,_,_,hu,clear⟩ := third_ne_excludes_ray hh E hr hrL.le a p hf base θ hn
  have hm := lt_min (sub_pos.mpr hl) (sub_pos.mpr (hu hrL))
  obtain ⟨t,ht,s,hs,hz⟩ := (clear.and (walls θ _ hm)).exists
  exact ht.self_of_nhds s ⟨by linarith only [(abs_lt.mp (hs.trans_le (min_le_left ..))).1],
    by linarith only [(abs_lt.mp (hs.trans_le (min_le_right ..))).2]⟩ hz

/-- At either original wall of the concrete first-mode reference, the
sandwich and the physical zero condition give the third-ray wall equation. -/
theorem third_zero_of_reference_wall {h L r : ℝ} (hh : 0 < h) (E : Emitter h)
    (hr : h < r) (hrL : r < L) (β a : ℝ) {f : Regular L → Coefficients}
    (hf : DifferentiableAt ℝ f (Reference.target (plane L 0) β a))
    (hf₀ : f (Reference.target (plane L 0) β a) = Reference.firstOutgoing Hankel.H h β)
    {K : ℝ → Set ℂ} (sandwich : OneWaveLevel.Sandwich (𝓝[>] 0) r K)
    (walls : ∀ᶠ t : ℝ in 𝓝[>] 0, IsClosed (K t) ∧ ∀ z ∈ frontier (K t),
      total h L (thirdRefittedState a (Reference.target (plane L 0) β a) f t) z = 0) :
    ∀ θ, thirdTraceQuadrature h r
      ((fderiv ℝ f (Reference.target (plane L 0) β a)) (thirdIncident L 0 a)) θ = 0 := by
  apply third_zero_of_moving_zeros hh E hr hrL a _ hf
  · rw [hf₀]
    exact realRayReference_firstOutgoing hh β a
  · exact ray_zeros_of_sandwich (hh.trans hr) sandwich walls

/-- For a C¹ coefficient branch the ray exclusion also persists after refitting
every input in a neighborhood of the perturbed illumination. -/
theorem third_ne_excludes_refitted_ray {h L r : ℝ} (hh : 0 < h) (E : Emitter h)
    (hr : h < r) (hrL : r ≤ L) (a : ℝ) (p : Regular L) {f : Regular L → Coefficients}
    (hf : ContDiffAt ℝ 1 f p) (base : RealRayReference h L (f p,p)) (θ : Regular.Angular)
    (hne : thirdTraceQuadrature h r ((fderiv ℝ f p) (thirdIncident L 0 a)) θ ≠ 0) :
    ∃ l u : ℝ, h < l ∧ l < r ∧ r ≤ u ∧ u ≤ L ∧ (r < L → r < u) ∧
      ∀ᶠ t : ℝ in 𝓝[>] 0, ∀ᶠ v in 𝓝 (p+t • thirdIncident L 0 a),
        ∀ s ∈ Icc l u, total h L (f v,v) (Regular.polar s θ) ≠ 0 := by
  obtain ⟨l,u,hl,lr,ru,uL,hu,clear⟩ := third_ne_excludes_ray hh E hr hrL a p
    (hf.differentiableAt (by decide)) base θ hne
  have hid : Tendsto (fun t : ℝ => t) (𝓝[>] 0) (𝓝 0) := nhdsWithin_le_nhds
  have path : Tendsto (fun t : ℝ => p+t • thirdIncident L 0 a) (𝓝[>] 0) (𝓝 p) := by
    simpa using ((tendsto_const_nhds (x:=p)).add
      (hid.smul
        (tendsto_const_nhds (x:=thirdIncident L 0 a))))
  refine ⟨l,u,hl,lr,ru,uL,hu,?_⟩
  filter_upwards [clear,path (hf.eventually (by decide))] with t ht hdiff
  change ContDiffAt ℝ 1 f (p+t • thirdIncident L 0 a) at hdiff
  exact (hdiff.continuousAt.prodMk continuousAt_id) ht

end OneWave.Observation
