import OneWaveRegularInterior
import Mathlib.Topology.UniformSpace.UniformApproximation

/-! # Local uniform limits of physical Helmholtz fields -/

open Set Metric Topology Filter InnerProductSpace
open scoped Classical
noncomputable section

namespace OneWave.Regular

theorem of_uniform_limit {ι : Type*} {l : Filter ι} [l.NeBot] {R : ℝ}
    {u : ι → ℂ → ℂ} {f : ℂ → ℂ} (hu : ∀ᶠ i in l, HelmholtzNear (closedBall 0 R) (u i))
    (lim : TendstoUniformlyOn u f l (closedBall 0 R)) :
    ∃ F : Regular R, EqOn (value F) f (closedBall 0 R) := by
  have hf := lim.continuousOn (hu.mono fun i hi ↦ hi.analytic.continuousOn)
  let g : C(DiskDomain R,ℂ) := ⟨_,continuousOn_iff_continuous_restrict.mp hf⟩
  have hg : g ∈ closure (classicalWaves R : Set C(DiskDomain R,ℂ)) := by
    apply Metric.mem_closure_iff.mpr
    intro ε he
    obtain ⟨i,hi,h⟩ := (hu.and (Metric.tendstoUniformlyOn_iff.mp lim (ε/2) (half_pos he))).exists
    let gi := (ofField (u i) hi).1
    refine ⟨gi,⟨u i,hi,fun _ ↦ rfl⟩,?_⟩
    rw [dist_eq_norm]
    exact (((g-gi).norm_le (half_pos he).le).mpr (fun x ↦ (h x x.property).le)).trans_lt (half_lt_self he)
  exact ⟨⟨g,hg⟩,fun z hz ↦ value_on _ hz⟩

theorem closedBall_limit {ι : Type*} {l : Filter ι} [l.NeBot] {u : ι → ℂ → ℂ} {f : ℂ → ℂ}
    {c : ℂ} {r : ℝ} (hr : 0<r) (hu : ∀ᶠ i in l, HelmholtzNear (closedBall c r) (u i))
    (lim : TendstoUniformlyOn u f l (closedBall c r)) :
    AnalyticAt ℝ f c ∧ laplacian f c = -f c := by
  have sub : MapsTo (fun x : ℂ ↦ c+x) (closedBall 0 r) (closedBall c r) := fun x hx ↦ by
    simpa [mem_closedBall,dist_eq_norm] using hx
  obtain ⟨F,he⟩ := of_uniform_limit (u:=fun i x ↦ u i (c+x)) (f:=fun x ↦ f (c+x))
    (hu.mono fun i hi ↦ (hi.translate c).mono sub) ((lim.comp (fun x : ℂ ↦ c+x)).mono sub)
  have hc := interior_equation F (mem_ball_self hr)
  have hnear : (fun x ↦ f (c+x)) =ᶠ[𝓝 (0:ℂ)] value F :=
    mem_of_superset (closedBall_mem_nhds _ hr) (fun x hx ↦ (he hx).symm)
  have htrans := hc.1.congr hnear.symm
  have hback : AnalyticAt ℝ f c := by
    have hd : AnalyticAt ℝ (fun x : ℂ ↦ x-c) c := analyticAt_id.sub analyticAt_const
    have ha := (show AnalyticAt ℝ (fun x ↦ f (c+x)) (c-c) by simpa using htrans).comp (f := fun x : ℂ ↦ x-c) hd
    simpa [Function.comp_def] using ha
  have hLap := (laplacian_congr_nhds hnear).self_of_nhds.trans hc.2
  have he₀ := he (mem_closedBall_self hr.le)
  change value F 0=f (c+0) at he₀
  rw [he₀] at hLap
  refine ⟨hback,?_⟩
  simpa [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis,iteratedFDeriv_comp_add_left] using hLap

theorem local_limit {ι : Type*} {l : Filter ι} [l.NeBot] {u : ι → ℂ → ℂ} {f : ℂ → ℂ}
    {G : Set ℂ} (hG : IsOpen G)
    (hu : ∀ᶠ i in l, AnalyticOnNhd ℝ (u i) G ∧ ∀ z ∈ G, laplacian (u i) z = -u i z)
    (lim : ∀ K ⊆ G, IsCompact K → TendstoUniformlyOn u f l K) {z : ℂ} (hz : z ∈ G) :
    AnalyticAt ℝ f z ∧ laplacian f z = -f z := by
  obtain ⟨r,hr,sub⟩ := Metric.nhds_basis_closedBall.mem_iff.mp (hG.mem_nhds hz)
  exact closedBall_limit hr (hu.mono fun i hi ↦ ⟨G,hG,sub,hi⟩) (lim _ sub (isCompact_closedBall z r))

end OneWave.Regular
