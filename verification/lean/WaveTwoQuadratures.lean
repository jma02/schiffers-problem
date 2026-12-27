import WaveTwoQuadraturesPlanes
import WaveTwoQuadraturesRadiation
import WaveTwoQuadraturesWall

/-! # Independence of the four real quadratures at two incident directions -/

open Set Filter Topology Metric
noncomputable section

namespace Schiffer.Wave
variable {p r : Wave ℂ} {D B : Set ℂ} {u v : ℂ → ℂ}

private theorem incident_pair_zero_on_wall (hu : p.Solves D u) (hv : r.Solves D v)
    (compact : IsCompact D) (conn : IsPreconnected Dᶜ) (hk : r.k = p.k) (sub : B ⊆ Dᶜ)
    (op : IsOpen B) (ne : B.Nonempty) (A C : ℂ)
    (rel : ∀ x ∈ B, (A*u x+C*v x).re = 0) :
    ∀ x ∈ frontier D, A*p.plane x+C*r.plane x = 0 := by
  let T (x : ℂ) := A*u x+C*v x
  let P (x : ℂ) := A*p.plane x+C*r.plane x
  have analyticT : AnalyticOnNhd ℝ T Dᶜ := fun x hx =>
    (analyticAt_const.mul (hu.analytic x hx)).add (analyticAt_const.mul (hv.analytic x hx))
  have analyticP (x : ℂ) : AnalyticAt ℝ P x :=
    (analyticAt_const.mul (p.plane_analytic x)).add (analyticAt_const.mul (r.plane_analytic x))
  obtain ⟨x,hx⟩ := ne
  have ra : AnalyticOnNhd ℝ (Complex.re ∘ T) Dᶜ :=
    fun y hy => (Complex.reCLM.analyticAt _).comp (analyticT y hy)
  have reT := ra.eqOn_zero_of_preconnected_of_eventuallyEq_zero conn (sub hx)
    (show Complex.re ∘ T =ᶠ[𝓝 x] 0 from mem_of_superset (op.mem_nhds hx) (fun y hy => rel y hy))
  let f (x : ℂ) := A * p.scattered u x + C * r.scattered v x
  have split (y : ℂ) : T y = P y + f y := by simp [T,P,f,scattered]; ring
  have close : Tendsto f (cocompact ℂ) (𝓝 0) := by
    simpa only [mul_zero,add_zero] using (hu.far.decay.const_mul A).add (hv.far.decay.const_mul C)
  have realLim : Tendsto (fun y => -(f y).re) (cocompact ℂ) (𝓝 0) := by
    simpa using ((Complex.continuous_re.tendsto (0:ℂ)).comp close).neg
  have hPlane := plane_pair_re_eq_zero hk A C (realLim.congr' (by
    filter_upwards [compact.compl_mem_cocompact] with y hy
    have h : (T y).re = 0 := reT hy
    rw [split,Complex.add_re] at h
    change -(f y).re = (P y).re
    linarith))
  have near := scattered_pair_zero_near_infinity hu hv compact hk A C (by
    intro y hy
    have h : (T y).re = 0 := reT hy
    rw [split,Complex.add_re,show (P y).re = 0 from hPlane y,zero_add] at h
    exact h)
  obtain ⟨K,hK,off⟩ := mem_cocompact.mp near
  obtain ⟨y,hy⟩ := nonempty_compl.mpr (hK.union compact).ne_univ
  have localEq : T =ᶠ[𝓝 y] P := by
    filter_upwards [(hK.union compact).isClosed.isOpen_compl.mem_nhds hy] with z hz
    have fz : f z = 0 := off (fun h => hz (Or.inl h))
    rw [split,fz,add_zero]
  have all := analyticT.eqOn_of_preconnected_of_eventuallyEq (fun y _ => analyticP y)
    conn (show y ∈ Dᶜ from fun h => hy (Or.inr h)) localEq
  have contT : Continuous T := (continuous_const.mul hu.continuous).add (continuous_const.mul hv.continuous)
  have endEq := all.closure contT (continuous_iff_continuousAt.mpr fun y => (analyticP y).continuousAt)
  intro z hz
  have hm := compact.isClosed.frontier_subset hz
  have hc : z ∈ closure Dᶜ := (frontier_eq_closure_inter_closure (s:=D) ▸ hz).2
  have he := endEq hc
  simpa [T,P,hu.zero z hm,hv.zero z hm] using he.symm

/-- For two distinct incident directions at one positive frequency on the same
obstacle, the real and imaginary parts of both total fields are linearly
independent on each nonempty open subset of its exterior. -/
theorem Solves.two_quadratures (hu : p.Solves D u)
    (hv : r.Solves D v) (compact : IsCompact D) (conn : IsPreconnected Dᶜ)
    (material : (interior D).Nonempty) (hk : r.k = p.k) (hd : r.d ≠ p.d) (sub : B ⊆ Dᶜ) (op : IsOpen B) (ne : B.Nonempty)
    {a b c e : ℝ} (rel : ∀ x ∈ B, a*(u x).re+b*(u x).im+c*(v x).re+e*(v x).im = 0) :
    a=0 ∧ b=0 ∧ c=0 ∧ e=0 := by
  let A : ℂ := ⟨a,-b⟩
  let C : ℂ := ⟨c,-e⟩
  have wall := incident_pair_zero_on_wall hu hv compact conn hk sub op ne A C (by
      intro x hx
      simp only [Complex.add_re,Complex.mul_re,A,C]
      linarith only [rel x hx])
  obtain ⟨hA,hC⟩ := two_planes_wall_zero compact material hk hd A C wall
  exact ⟨congrArg Complex.re hA,by simpa [A] using congrArg Complex.im hA,
    congrArg Complex.re hC,by simpa [C] using congrArg Complex.im hC⟩

end Schiffer.Wave
