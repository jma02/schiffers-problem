import FiniteTheorem
import FiniteRankDirections

/-!
# Choosing a second direction after the first measurement

A direction is exceptional exactly when two distinct candidates survive
some common second pattern there. The exceptional set is finite and
depends only on the first experiment. Every sufficiently small nonzero
change in direction works, and such changes exist in dimension at least two.
-/

open Set Filter Topology MeasureTheory InnerProductSpace Metric
open scoped Classical RealInnerProductSpace
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

namespace Wave

def exceptional (p : Wave E) : Set E :=
  {d | ∃ q : Wave E, q.k = p.k ∧ q.d = d ∧ ¬ (p.candidates ∩ q.candidates).Subsingleton}

theorem exceptional_unit (p : Wave E) : p.exceptional ⊆ sphere 0 1 := by
  rintro _ ⟨q,_,rfl,_⟩
  simpa [mem_sphere] using q.unit

theorem exceptional_finite (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) :
    p.exceptional.Finite := by
  let F := p.candidates
  let A (D J : Set E) := {d | ∃ q : Wave E, q.k = p.k ∧ q.d = d ∧
    D ∈ q.candidates ∧ J ∈ q.candidates}
  have hf : F.Finite := p.candidates_finite hn
  have hall : (⋃ D ∈ F, ⋃ J ∈ F \ {D}, A D J).Finite := by
    apply hf.biUnion
    intro D hD
    apply (hf.subset (diff_subset (t := {D}))).biUnion
    intro J hJ
    exact finite_agreement_directions D J p.k hD.2.1 hJ.1.2.1
      (Ne.symm (show J ≠ D from hJ.2)) hn
  apply hall.subset
  rintro d ⟨q,hk,hd,hnsub⟩
  by_contra he
  apply hnsub
  intro D hD J hJ
  by_contra hne
  exact he (mem_biUnion hD.1 (mem_biUnion (show J ∈ F \ {D} from ⟨hJ.1,Ne.symm hne⟩)
    (show d ∈ A D J from ⟨q,hk,hd,hD.2,hJ.2⟩)))

/-- The exception set is defined independently of the second measurement. -/
theorem two_waves (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) :
    ∃ S ⊆ sphere (0:E) 1, S.Finite ∧ ∀ q : Wave E, q.k = p.k → q.d ∉ S →
      (p.candidates ∩ q.candidates).Subsingleton := by
  refine ⟨p.exceptional,p.exceptional_unit,p.exceptional_finite hn,?_⟩
  intro q hk hd
  exact by_contra fun h => hd ⟨q,hk,rfl,h⟩

/-- There is a punctured neighborhood in which all second directions work. -/
theorem nearby_directions (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) :
    ∃ ε > 0, ∀ q : Wave E, q.k = p.k → 0 < dist q.d p.d → dist q.d p.d < ε →
      (p.candidates ∩ q.candidates).Subsingleton := by
  have hf : (p.exceptional \ {p.d}).Finite := (p.exceptional_finite hn).subset diff_subset
  obtain ⟨ε,hε,hs⟩ := isOpen_iff.mp hf.isClosed.isOpen_compl p.d (by simp)
  refine ⟨ε,hε,?_⟩
  intro q hk hne hlt
  by_contra h
  exact hs (mem_ball.mpr hlt) ⟨⟨q,hk,rfl,h⟩,dist_pos.mp hne⟩

/-- A suitable unit direction can be chosen before the second field or its
pattern is known. It can be chosen as close as desired to the first. -/
theorem adaptive_second_wave (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) {δ : ℝ} (hδ : 0 < δ) :
    ∃ d : E, ‖d‖ = 1 ∧ 0 < dist d p.d ∧ dist d p.d < δ ∧
      ∀ q : Wave E, q.k = p.k → q.d = d → (p.candidates ∩ q.candidates).Subsingleton := by
  obtain ⟨ε,hε,hs⟩ := p.nearby_directions hn
  let t := min 1 (min δ ε / 2)
  have ht : 0 < t := lt_min zero_lt_one (half_pos (lt_min hδ hε))
  have ht' : t ≤ min δ ε / 2 := min_le_right ..
  have hd : t < δ := by linarith [min_le_left δ ε]
  have he : t < ε := by linarith [min_le_right δ ε]
  have ha : p.d ∈ sphere (0:E) 1 := by simpa [mem_sphere] using p.unit
  have hb : -p.d ∈ sphere (0:E) 1 := by simpa [mem_sphere] using p.unit
  have h := (isPreconnected_sphere (Module.one_lt_rank_of_one_lt_finrank hn) (0:E) 1).intermediate_value ha hb (continuous_const.dist continuous_id).continuousOn
      (f := fun x => dist p.d x)
  have htwo : dist p.d (-p.d) = 2 := by
    rw [dist_eq_norm, sub_neg_eq_add, ← two_smul ℝ, norm_smul, p.unit]
    norm_num
  obtain ⟨d,hu,heq⟩ := h (show t ∈ Icc (dist p.d p.d) (dist p.d (-p.d)) from by
    rw [dist_self,htwo]; exact ⟨ht.le,(min_le_left _ _).trans (by norm_num)⟩)
  have heq' : dist d p.d = t := (dist_comm _ _).trans heq
  refine ⟨d,by simpa [mem_sphere] using hu,heq' ▸ ht,heq' ▸ hd,?_⟩
  intro q hk hqd
  apply hs q hk <;> rwa [hqd,heq']

end Wave
end Schiffer
