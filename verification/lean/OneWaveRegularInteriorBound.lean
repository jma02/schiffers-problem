import OneWaveRegularEstimates
import Mathlib.Topology.MetricSpace.Thickening

/-! # Interior derivative estimates from sup bounds for Helmholtz solutions -/

open Set Metric Filter Topology InnerProductSpace
noncomputable section

namespace OneWave.Regular

/-- A uniform bound for the field on an open set controls each derivative on
a compact subset. The constant depends on the sets and derivative order. -/
theorem interior_bound {G K : Set ℂ} (hG : IsOpen G) (hK : IsCompact K) (sub : K ⊆ G) (n : ℕ) :
    ∃ C ≥ (0:ℝ), ∀ (f : ℂ → ℂ), AnalyticOnNhd ℝ f G → (∀ z ∈ G, laplacian f z = -f z) →
      ∀ B ≥ (0:ℝ), (∀ z ∈ G, ‖f z‖≤B) → ∀ x ∈ K, ‖iteratedFDeriv ℝ n f x‖≤C*B := by
  obtain ⟨r,hr,hsub⟩ := hK.exists_cthickening_subset_open hG sub
  have h₀ : {(0:ℂ)} ⊆ ball 0 r := singleton_subset_iff.mpr (mem_ball_self hr)
  obtain ⟨C,hC,hd⟩ := derivative_bound isCompact_singleton h₀ n
  refine ⟨C,hC,fun f ha he B hB hb x hx ↦ ?_⟩
  have hs : closedBall x r ⊆ G := (closedBall_subset_cthickening hx r).trans hsub
  have near : HelmholtzNear (closedBall x r) f := ⟨G,hG,hs,ha,he⟩
  have maps : MapsTo (fun z : ℂ ↦ x+z) (closedBall 0 r) (closedBall x r) := fun z hz ↦ by
    simpa [mem_closedBall,dist_eq_norm] using hz
  have hf := (near.translate x).mono maps
  let F := ofField (fun z ↦ f (x+z)) hf
  have hn : ‖F‖≤B := (F.1.norm_le hB).mpr fun z ↦ hb _ (hs (maps z.property))
  have eqn : value F =ᶠ[𝓝 (0:ℂ)] (fun z ↦ f (x+z)) :=
    mem_of_superset (closedBall_mem_nhds _ hr) (fun _ hz ↦ ofField_value hf hz)
  have h := (hd 0 (mem_singleton _) F).trans (mul_le_mul_of_nonneg_left hn hC)
  rw [(eqn.iteratedFDeriv ℝ n).self_of_nhds] at h
  simpa only [iteratedFDeriv_comp_add_left,add_zero] using h

/-- Sup-bound convergence of differences of Helmholtz fields implies C²
convergence on compact interior sets. The parameters may range in any space. -/
theorem c2ZeroOn_of_uniform_control {ι : Type*} {l : Filter ι} {w : ι → ℂ → ℂ}
    {G K : Set ℂ} (hG : IsOpen G) (hK : IsCompact K) (sub : K ⊆ G)
    (hu : ∀ᶠ i in l, AnalyticOnNhd ℝ (w i) G ∧ ∀ z ∈ G, laplacian (w i) z= -w i z)
    (hc : ∀ ε>0, ∀ᶠ i in l, ∀ z ∈ G, ‖w i z‖≤ε) : OneWaveLevel.C2ZeroOn l K w := by
  choose C hC hd using interior_bound hG hK sub
  let M := C 0+C 1+C 2+1
  have hm : 0<M := by dsimp [M]; linarith [hC 0,hC 1,hC 2]
  intro ε he
  filter_upwards [hu,hc (ε/M) (div_pos he hm)] with i hi hb z hz n hn
  apply (hd n _ hi.1 hi.2 _ (div_nonneg he.le hm.le) hb _ hz).trans
  have ht : C n≤M := by dsimp [M]; interval_cases n <;> linarith [hC 0,hC 1,hC 2]
  exact (mul_le_mul_of_nonneg_right ht (div_nonneg he.le hm.le)).trans_eq (by field_simp)

/-- Sup-bounded linear readout of Helmholtz fields sends convergence in
an arbitrary real normed parameter space to interior spatial C² convergence. -/
theorem c2ZeroOn_of_parameter {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]
    {ι : Type*} {l : Filter ι} {v : ι → V} {v₀ : V} (hv : Tendsto v l (𝓝 v₀))
    (U : V →ₗ[ℝ] (ℂ → ℂ)) {G K : Set ℂ} (hG : IsOpen G) (hK : IsCompact K) (sub : K ⊆ G)
    (hU : ∀ w, AnalyticOnNhd ℝ (U w) G ∧ ∀ z ∈ G, laplacian (U w) z= -U w z)
    {B : ℝ} (bound : ∀ w z, z ∈ G → ‖U w z‖≤B*‖w‖) :
    OneWaveLevel.C2ZeroOn l K (fun i x ↦ U (v i) x-U v₀ x) := by
  have heq (i : ι) : (fun x ↦ U (v i) x-U v₀ x)=U (v i-v₀) := by rw [map_sub]; rfl
  rw [show (fun i x ↦ U (v i) x-U v₀ x)=(fun i ↦ U (v i-v₀)) from funext heq]
  apply c2ZeroOn_of_uniform_control hG hK sub (Eventually.of_forall fun i ↦ hU (v i-v₀))
  intro ε he
  have h : Tendsto (fun i ↦ B*‖v i-v₀‖) l (𝓝 0) := by
    simpa using ((hv.sub_const v₀).norm.const_mul B)
  filter_upwards [h.eventually (gt_mem_nhds he)] with i hi z hz using (bound _ _ hz).trans hi.le

end OneWave.Regular
