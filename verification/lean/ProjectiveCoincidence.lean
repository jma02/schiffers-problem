import ProjectiveLocal
import ProjectiveCluster
import Mathlib.Analysis.Analytic.IsolatedZeros
import Mathlib.Topology.Instances.Real.Lemmas

/-!
# Finite intersections with a compact analytic curve

The target can be a Banach space. The second parametrization may
wrap around its image and the first curve need not be immersed.
-/

open Filter Set Topology

namespace Schiffer.Projective
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]
  {f g : ℝ → E} {K L : Set ℝ}

theorem arc_of_accumulation (af : ∀ t, AnalyticAt ℝ f t) (ag : ∀ s, AnalyticAt ℝ g s)
    (reg : ∀ s, deriv g s ≠ 0) (hk : IsCompact K) (cover : range g ⊆ g '' K)
    {t : ℝ} (acc : ∃ᶠ a in 𝓝[≠] t, f a ∈ range g) :
    ∃ u : ℝ → ℝ, AnalyticAt ℝ u t ∧ ∀ᶠ a in 𝓝 t, f a = g (u a) := by
  obtain ⟨s,_,eq,near⟩ := transfer
    (continuous_iff_continuousAt.mpr fun a => (af a).continuousAt)
    (continuous_iff_continuousAt.mpr fun b => (ag b).continuousAt) hk
    (acc.mono fun _ h => cover h)
  obtain ⟨h,an,inv⟩ := local_graph (ag s) (reg s)
  rw [← eq] at an
  have u : AnalyticAt ℝ (h ∘ f) t := an.comp (af t)
  refine ⟨h ∘ f,u,?_⟩
  apply ((af t).eventually_eq_or_eventually_ne ((ag ((h ∘ f) t)).comp u)).resolve_right
  apply (near {b | h (g b) = b} inv).mono
  rintro a ⟨b,hb,hab⟩
  change h (g b) = b at hb
  simp only [Function.comp_apply,hab,hb]

/-- A single point of the first curve outside the second suffices.
The comparison contains every pair of independent angular parameters. -/
theorem finite_parameters (af : ∀ t, AnalyticAt ℝ f t) (ag : ∀ s, AnalyticAt ℝ g s)
    (reg : ∀ s, deriv g s ≠ 0) (hk : IsCompact K) (cover : range g ⊆ g '' K)
    (diff : ¬ range f ⊆ range g) (hl : IsCompact L) :
    {t ∈ L | f t ∈ range g}.Finite := by
  let V := interior (f ⁻¹' range g)
  have step (t : ℝ) (acc : ∃ᶠ a in 𝓝[≠] t, f a ∈ range g) : t ∈ V := by
    obtain ⟨u,_,near⟩ := arc_of_accumulation af ag reg hk cover acc
    exact mem_interior_iff_mem_nhds.mpr (near.mono fun a eq => ⟨u a,eq.symm⟩)
  have closed : IsClosed V := by
    apply isClosed_of_closure_subset
    intro t ht
    by_contra bad
    have remove : V \ {t} = V := by
      refine Subset.antisymm (fun _ h => h.1) ?_
      intro a ha
      exact ⟨ha,fun he => bad ((mem_singleton_iff.mp he) ▸ ha)⟩
    apply bad
    apply step
    have acc := mem_closure_ne_iff_frequently_within.mp (show t ∈ closure (V \ {t}) by
      rwa [remove])
    exact acc.mono fun _ h => (show V ⊆ f ⁻¹' range g from interior_subset) h
  by_contra hinf
  obtain ⟨t,_,ha⟩ := Set.Infinite.exists_accPt_of_subset_isCompact hinf hl
    (show {z ∈ L | f z ∈ range g} ⊆ L from fun _ h => h.1)
  have mem : t ∈ V := by
    apply step
    rw [frequently_nhdsWithin_iff]
    exact (accPt_iff_frequently.mp ha).mono fun _ h => ⟨h.2.2,h.1⟩
  have full := (isClopen_iff.mp (show IsClopen V from ⟨closed,isOpen_interior⟩)).resolve_left
    (Set.nonempty_iff_ne_empty.mp ⟨t,mem⟩)
  apply diff
  rintro _ ⟨z,rfl⟩
  exact (show V ⊆ f ⁻¹' range g from interior_subset) (show z ∈ V by rw [full]; exact mem_univ _)

end Schiffer.Projective
