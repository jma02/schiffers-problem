import OneWaveLevelPhysical
import Mathlib.Analysis.Normed.Operator.BanachSteinhaus
import Mathlib.Analysis.Calculus.LineDeriv.Basic

/-! # Uniform bounds for spatial derivatives of Banach-parametrized fields -/

open Set Metric Filter Topology
noncomputable section

namespace OneWaveLevel

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V] [CompleteSpace V]
  {U : V →ₗ[ℝ] (ℂ → ℂ)} {G : Set ℂ}

/-- Directional evaluations of each spatial derivative are continuous linear
maps of the parameter. The difference quotients converge pointwise in that
parameter, so Banach–Steinhaus applies without joint differentiability. -/
private theorem continuous_derivative_evaluation (hG : IsOpen G)
    (hu : ∀ v, AnalyticOnNhd ℝ (U v) G)
    (hbound : ∀ z ∈ G, ∃ C : ℝ, ∀ v, ‖U v z‖ ≤ C*‖v‖) (n : ℕ) :
    ∀ z ∈ G, ∀ m : Fin n → ℂ, ∃ A : V →L[ℝ] ℂ, ∀ v, A v = iteratedFDeriv ℝ n (U v) z m := by
  classical
  induction n with
  | zero =>
    intro z hz m
    obtain ⟨C,h⟩ := hbound z hz
    let A := (LinearMap.proj z).comp U
    exact ⟨A.mkContinuous C h,fun v ↦ rfl⟩
  | succ n ih =>
    intro z hz m
    let m' := Fin.tail m
    let A (x : ℂ) : V →L[ℝ] ℂ := if h : x ∈ G then (ih x h m').choose else 0
    have hA {x : ℂ} (hx : x ∈ G) (v : V) : A x v = iteratedFDeriv ℝ n (U v) x m' := by
      simp only [A,dif_pos hx]
      exact (ih x hx m').choose_spec v
    let D (t : ℝ) := t⁻¹ • (A (z+t • m 0)-A z)
    have hg : ∀ᶠ t : ℝ in 𝓝[≠] 0, z+t • m 0 ∈ G :=
      ((Continuous.tendsto' (f := fun t : ℝ ↦ z+t • m 0) (by fun_prop) 0 z (by simp)).mono_left nhdsWithin_le_nhds).eventually (hG.mem_nhds hz)
    have he (v : V) : Tendsto (fun t ↦ D t v) (𝓝[≠] 0) (𝓝 (iteratedFDeriv ℝ (n+1) (U v) z m)) := by
      have hd : DifferentiableAt ℝ (iteratedFDeriv ℝ n (U v)) z :=
        (((hu v z hz).contDiffAt (n := (n : WithTop ℕ∞)+1)).iteratedFDeriv_right
          (m:=1) (by simp [add_comm])).differentiableAt le_rfl
      have H := (hd.hasFDerivAt.hasLineDerivAt (m 0)).tendsto_slope_zero
      have H' := ((continuous_eval_const m').tendsto _).comp H
      apply H'.congr'
      filter_upwards [hg] with t ht
      change t⁻¹ • (iteratedFDeriv ℝ n (U v) (z+t • m 0) m' - iteratedFDeriv ℝ n (U v) z m') =
        t⁻¹ • (A (z+t • m 0) v-A z v)
      rw [hA ht,hA hz]
    exact ⟨continuousLinearMapOfTendsto D (tendsto_pi_nhds.mpr he),fun v ↦ rfl⟩

/-- On each compact interior set, every fixed-order spatial derivative is
bounded uniformly by the norm of the parameter. -/
theorem uniform_derivative_bound (hG : IsOpen G) (hu : ∀ v, AnalyticOnNhd ℝ (U v) G)
    (hbound : ∀ z ∈ G, ∃ C : ℝ, ∀ v, ‖U v z‖ ≤ C*‖v‖)
    {S : Set ℂ} (hS : IsCompact S) (hg : S ⊆ G) (n : ℕ) :
    ∃ C ≥ (0:ℝ), ∀ z ∈ S, ∀ v, ‖iteratedFDeriv ℝ n (U v) z‖ ≤ C*‖v‖ := by
  classical
  let T := S × (Fin n → ℂ)
  let p (m : Fin n → ℂ) := ∏ j, ‖m j‖
  have hp (m : Fin n → ℂ) : 0≤p m := by dsimp [p]; positivity
  let A (i : T) := (continuous_derivative_evaluation hG hu hbound n i.1 (hg i.1.property) i.2).choose
  have he (i : T) (v : V) : A i v = iteratedFDeriv ℝ n (U v) i.1 i.2 :=
    (continuous_derivative_evaluation hG hu hbound n i.1 (hg i.1.property) i.2).choose_spec v
  let B (i : T) := (p i.2)⁻¹ • A i
  have bdd (v : V) : ∃ C, ∀ i, ‖B i v‖ ≤ C := by
    obtain ⟨C,hC⟩ := hS.exists_bound_of_continuousOn (f:=iteratedFDeriv ℝ n (U v))
      (fun z hz ↦ (((hu v z (hg hz)).contDiffAt (n := (n:WithTop ℕ∞))).iteratedFDeriv_right
        (m:=0) (by simp)).continuousAt.continuousWithinAt)
    refine ⟨max 0 C,fun i ↦ ?_⟩
    have H := (iteratedFDeriv ℝ n (U v) i.1).le_opNorm i.2
    change ‖iteratedFDeriv ℝ n (U v) i.1 i.2‖ ≤ _ * p i.2 at H
    rw [show B i v = (p i.2)⁻¹ • A i v from rfl,norm_smul,Real.norm_eq_abs,abs_of_nonneg (inv_nonneg.mpr (hp _)),he]
    by_cases h : p i.2=0
    · simp [h]
    · calc
        _ ≤ (p i.2)⁻¹ * (‖iteratedFDeriv ℝ n (U v) i.1‖ * p i.2) := by gcongr
        _ = _ := by field_simp
        _ ≤ _ := (hC i.1 i.1.property).trans (le_max_right ..)
  obtain ⟨C,hC⟩ := banach_steinhaus bdd
  refine ⟨max 0 C,le_max_left ..,fun z hz v ↦ ContinuousMultilinearMap.opNorm_le_bound (by positivity) (fun m ↦ ?_)⟩
  let i : T := (⟨z,hz⟩,m)
  by_cases h : p m=0
  · apply ((iteratedFDeriv ℝ n (U v) z).le_opNorm m).trans
    change _ * p m ≤ _ * p m
    simp [h]
  · have H := (B i).le_opNorm v
    rw [show B i v = (p m)⁻¹ • A i v from rfl,norm_smul,Real.norm_eq_abs,abs_of_nonneg (inv_nonneg.mpr (hp _)),he] at H
    change ‖iteratedFDeriv ℝ n (U v) z m‖ ≤ _ * p m
    calc
      _ = ((p m)⁻¹ * ‖iteratedFDeriv ℝ n (U v) z m‖) * p m := by field_simp
      _ ≤ (‖B i‖*‖v‖)*p m := mul_le_mul_of_nonneg_right H (hp _)
      _ ≤ _ := by gcongr; exact (hC i).trans (le_max_right ..)

/-- Spatial C² convergence follows from convergence of the Banach parameters
and pointwise boundedness of value evaluation on an open neighborhood. -/
theorem c2ZeroOn_of_linear_parameter {ι : Type*} {l : Filter ι} {v : ι → V} {v₀ : V}
    (hv : Tendsto v l (𝓝 v₀)) (hG : IsOpen G) (hu : ∀ w, AnalyticOnNhd ℝ (U w) G)
    (hbound : ∀ z ∈ G, ∃ C : ℝ, ∀ w, ‖U w z‖ ≤ C*‖w‖)
    {S : Set ℂ} (hS : IsCompact S) (hg : S ⊆ G) :
    C2ZeroOn l S (fun i z ↦ U (v i) z-U v₀ z) := by
  choose C hC hB using uniform_derivative_bound hG hu hbound hS hg
  let M := C 0+C 1+C 2+1
  have hm : 0<M := by dsimp [M]; linarith [hC 0,hC 1,hC 2]
  intro ε he
  filter_upwards [hv.eventually (ball_mem_nhds v₀ (div_pos he hm))] with i hi z hz n hn
  have hfn : (fun z ↦ U (v i) z-U v₀ z) = U (v i-v₀) := by rw [map_sub]; rfl
  rw [hfn]
  apply (hB n z hz _).trans
  have hM (k : ℕ) (hk : k≤2) : C k≤M := by
    dsimp [M]
    interval_cases k <;> linarith [hC 0,hC 1,hC 2]
  have hnrm : ‖v i-v₀‖ < ε/M := by simpa [mem_ball,dist_eq_norm] using hi
  exact (mul_le_mul_of_nonneg_right (hM n hn) (norm_nonneg _)).trans
    (by rw [mul_comm]; exact ((lt_div_iff₀ hm).mp hnrm).le)

/-- This form only uses linear readout at points of the open set. Values
chosen to extend the family outside its physical domain are unrestricted. -/
theorem c2ZeroOn_of_local_parameter {ι : Type*} {l : Filter ι} {v : ι → V} {v₀ : V}
    (hv : Tendsto v l (𝓝 v₀)) (hG : IsOpen G) {f : V → ℂ → ℂ}
    (ha : ∀ w, AnalyticOnNhd ℝ (f w) G)
    (heval : ∀ z ∈ G, ∃ A : V →L[ℝ] ℂ, ∀ w, A w=f w z)
    {S : Set ℂ} (hS : IsCompact S) (hg : S ⊆ G) :
    C2ZeroOn l S (fun i z ↦ f (v i) z-f v₀ z) := by
  classical
  let A (z : ℂ) := if h : z ∈ G then (heval z h).choose else 0
  let U : V →ₗ[ℝ] (ℂ → ℂ) := LinearMap.pi fun z ↦ (A z).toLinearMap
  have he (w : V) {z : ℂ} (hz : z ∈ G) : U w z=f w z := by
    change A z w = _
    simp only [A,dif_pos hz]
    exact (heval z hz).choose_spec w
  have eqn (w : V) {z : ℂ} (hz : z ∈ G) : U w =ᶠ[𝓝 z] f w :=
    mem_of_superset (hG.mem_nhds hz) (fun _ hy ↦ he w hy)
  have hU (w : V) : AnalyticOnNhd ℝ (U w) G :=
    fun z hz ↦ (ha w z hz).congr (eqn w hz).symm
  have H := c2ZeroOn_of_linear_parameter hv hG hU
    (fun z _ ↦ ⟨‖A z‖,fun w ↦ (A z).le_opNorm w⟩) hS hg
  intro ε hε
  filter_upwards [H ε hε] with i hi z hz n hn
  have hh := (eqn (v i) (hg hz)).sub (eqn v₀ (hg hz))
  rw [show iteratedFDeriv ℝ n (fun y ↦ f (v i) y-f v₀ y) z =
    iteratedFDeriv ℝ n (fun y ↦ U (v i) y-U v₀ y) z from (hh.iteratedFDeriv ℝ n).self_of_nhds.symm]
  exact hi z hz n hn

/-- The two-wall construction for a perturbation family linear in Banach
parameters. Only the reference member is prescribed by a radial formula. -/
theorem nested_flux_of_linear_parameter {ι : Type*} {l : Filter ι} [l.IsCountablyGenerated]
    {r a b R L : ℝ} (hr : 0<r) (hra : r<a) (hab : a<b) (hbR : b<R) (hRL : R≤L)
    {Z : ℝ → ℝ} (hZ : ∀ t>0, AnalyticAt ℝ Z t)
    (hode : ∀ t ∈ Ioo a b, t^2*deriv (deriv Z) t+t*deriv Z t+(t^2-1)*Z t=0)
    (hZa : Z a=0) (hZb : Z b=0) (hda : deriv Z a≠0) (hdb : deriv Z b≠0)
    {v : ι → V} {v₀ : V} (hv : Tendsto v l (𝓝 v₀))
    (hG : IsOpen G) (hg : OneWave.Flux.band a b ⊆ G)
    (hu : ∀ w, AnalyticOnNhd ℝ (U w) G)
    (hbound : ∀ z ∈ G, ∃ C : ℝ, ∀ w, ‖U w z‖ ≤ C*‖w‖)
    (ref : EqOn (U v₀) (OneWave.Flux.radialMode (OneWave.Flux.firstMode Z)) G) :
    WallsWithFlux l r a b R L (fun i z ↦ (U (v i) z/z).re) (fun i ↦ U (v i)) := by
  have hS : IsCompact (OneWave.Flux.band a b) := (isCompact_closedBall (0:ℂ) (b+1)).inter_right
    (isClosed_le continuous_const continuous_norm)
  have hc := c2ZeroOn_of_linear_parameter hv hG hu hbound hS hg
  apply nested_flux hr hra hab hbR hRL hZ hode hZa hZb hda hdb (fun i ↦ (hu (v i)).mono hg)
  intro ε he
  filter_upwards [hc ε he] with i hi z hz n hn
  have hEq : (fun x ↦ U (v i) x - U v₀ x) =ᶠ[𝓝 z]
      (fun x ↦ U (v i) x - OneWave.Flux.radialMode (OneWave.Flux.firstMode Z) x) :=
    mem_of_superset (hG.mem_nhds (hg hz)) (fun x hx ↦ by change _ - U v₀ x = _; rw [ref hx])
  rw [← (hEq.iteratedFDeriv ℝ n).self_of_nhds]
  exact hi z hz n hn

end OneWaveLevel
