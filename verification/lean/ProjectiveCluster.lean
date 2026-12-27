import Mathlib.Topology.Algebra.Ring.Real
import Mathlib.Topology.Sequences

open Filter Set
open scoped Topology

namespace Schiffer.Projective

/-- Coincidences accumulating at `t` lift to coincidences accumulating at a single
parameter of the compact set `K`. -/
theorem transfer {E : Type*} [TopologicalSpace E] [T2Space E] {f g : ℝ → E}
    {K : Set ℝ} {t : ℝ} (hf : Continuous f) (hg : Continuous g) (hk : IsCompact K)
    (acc : ∃ᶠ a in 𝓝[≠] t, f a ∈ g '' K) :
    ∃ s ∈ K, f t = g s ∧ ∀ U ∈ 𝓝 s, ∃ᶠ a in 𝓝[≠] t, ∃ b ∈ U, f a = g b := by
  obtain ⟨a, ha, hhit⟩ := exists_seq_forall_of_frequently acc
  choose b hbK hba using hhit
  obtain ⟨s, hs, φ, hφ, hb⟩ := hk.tendsto_subseq hbK
  have haφ : Tendsto (a ∘ φ) atTop (𝓝[≠] t) := ha.comp hφ.tendsto_atTop
  refine ⟨s, hs, ?_, ?_⟩
  · apply tendsto_nhds_unique (hf.continuousAt.tendsto.comp (haφ.mono_right nhdsWithin_le_nhds))
    exact (hg.continuousAt.tendsto.comp hb).congr fun n => hba (φ n)
  · intro U hU
    apply haφ.frequently
    have hnear : ∀ᶠ n in atTop, b (φ n) ∈ U := hb hU
    exact hnear.frequently.mono fun n hn => ⟨b (φ n), hn, (hba (φ n)).symm⟩

end Schiffer.Projective
