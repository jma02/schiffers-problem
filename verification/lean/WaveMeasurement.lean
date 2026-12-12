import FinitePaper
import WaveExpansion
import WaveForwardUniqueness

/-! # Candidates with the inverse-radius error and the measured far-field map

The full complex observation is a function on the sphere. The auxiliary
extension to the ambient vector space never enters equality of observations.
For attained data, Rellich transfers the uniform error estimate to all
candidates, so the minimal witness also belongs to this precise class.
-/

open Set Metric Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

namespace Wave
open FiniteList

variable {p q : Wave E} {u : E → ℂ} {D : Set E}

omit [FiniteDimensional ℝ E] in
theorem FarExpansion.of_same_data (h : q.FarExpansion u) (hk : p.k=q.k) (hd : p.d=q.d)
    (hF : EqOn p.F q.F (sphere 0 1)) : p.FarExpansion u := by
  apply InverseRadius.congr h
  filter_upwards [(isCompact_singleton (x:=(0:E))).compl_mem_cocompact] with x hx
  have hn : ‖x‖ ≠ 0 := norm_ne_zero_iff.mpr (show x ≠ 0 from hx)
  have hs : direction x ∈ sphere (0:E) 1 := by simp [direction,norm_smul,hn]
  simp only [farError,scattered,plane,hk,hd,hF hs]

/-- Require the full asymptotic estimate in the problem, in addition to the
Helmholtz equation, sound-soft condition and uniform outgoing condition. -/
def measured (p : Wave E) : Set (Set E) :=
  {D | D.Nonempty ∧ Solid D ∧ ∃ u, p.Solves D u ∧ p.FarExpansion u}

theorem measured_subset (p : Wave E) : p.measured ⊆ p.candidates := by
  rintro J ⟨hn,hJ,v,hv,_⟩
  exact ⟨hn,hJ,v,hv⟩

theorem measured_of_same_data (h : D ∈ q.measured) (hk : p.k=q.k) (hd : p.d=q.d)
    (hF : EqOn p.F q.F (sphere 0 1)) : D ∈ p.measured := by
  obtain ⟨hn,hD,v,hv,hr⟩ := h
  exact ⟨hn,hD,v,hv.of_same_data hk hd hF,hr.of_same_data hk hd hF⟩

theorem expansion_of_measured (hn : 2 ≤ Module.finrank ℝ E) (ha : p.measured.Nonempty)
    (hD : Solid D) (hu : p.Solves D u) : p.FarExpansion u := by
  obtain ⟨J,_,hJ,v,hv,hr⟩ := ha
  exact hr.congr (p.rellich hn J D v u hJ hD hv hu)

theorem measured_eq_graph (hn : 2 ≤ Module.finrank ℝ E) (ha : p.measured.Nonempty) :
    p.measured = p.graphCandidates := by
  rw [graphCandidates_eq]
  refine Subset.antisymm p.measured_subset ?_
  rintro J ⟨h,hJ,v,hv⟩
  exact ⟨h,hJ,v,hv,expansion_of_measured hn ha hJ hv⟩

/-- The one-wave list in the exact remainder convention, including witnesses
in that same list. No solvability assumption is needed for unattained data. -/
theorem measured_list (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) :
    p.measured.Finite ∧
      (p.measured.Nonempty → ∃ H u, Minimal (· ∈ p.measured) H ∧
        p.Solves H u ∧ p.FarExpansion u ∧ (chambers u).Finite ∧
        Nat.clog 2 p.measured.ncard ≤ (chambers u).ncard) ∧
      ((connectedMembers p.measured).Nonempty →
        ∃ J ∈ connectedMembers p.measured, ∃ u, p.Solves J u ∧ p.FarExpansion u ∧
          (chambers u).Finite ∧
          (connectedMembers p.measured).ncard - 1 ≤ (chambers u).ncard) := by
  refine ⟨(p.candidates_finite hn).subset p.measured_subset,?_,?_⟩
  · intro ha
    have h := (p.one_wave_graph hn).2.1
    rw [← measured_eq_graph hn ha] at h
    obtain ⟨H,u,hm,hu,hf,hb⟩ := h ha
    exact ⟨H,u,hm,hu,expansion_of_measured hn ha hm.1.2.1 hu,hf,hb⟩
  · intro hc
    have ha : p.measured.Nonempty := hc.mono fun _ h => h.1
    have h := (p.one_wave_graph hn).2.2
    rw [← measured_eq_graph hn ha] at h
    obtain ⟨J,hJ,u,hu,hf,hb⟩ := h hc
    exact ⟨J,hJ,u,hu,expansion_of_measured hn ha hJ.1.2.1 hu,hf,hb⟩

/-- Transfer a candidate through equality of the observations on the sphere. -/
theorem same_observation {J : Set E} (hD : D ∈ p.measured) (hJ : J ∈ p.measured)
    (h₁ : D ∈ q.measured) {r : Wave E} (h₂ : J ∈ r.measured)
    (hk : q.k = p.k) (hk' : r.k = p.k) (hd : q.d = r.d)
    (hgood : q.d ∉ p.exceptional) (hF : EqOn q.F r.F (sphere 0 1)) : D = J := by
  have hj := measured_of_same_data h₂ (hk.trans hk'.symm) hd hF
  by_contra ne
  exact hgood ⟨q,hk,rfl,fun hs => ne (hs ⟨p.measured_subset hD,q.measured_subset h₁⟩
    ⟨p.measured_subset hJ,q.measured_subset hj⟩)⟩

end Wave

/-- A prescribed plane wave, before observing its far field. -/
structure Incidence (E : Type*) [NormedAddCommGroup E] where
  k : ℝ
  positive : 0 < k
  d : E
  unit : ‖d‖ = 1

namespace Incidence

variable (a : Incidence E)

def record (F : E → ℂ) : Wave E := ⟨a.k,a.positive,a.d,a.unit,F⟩

/-- The domain is exactly the nonempty admissible solids for which a
classical solution and full far-field expansion exist at this incidence. -/
def domain := {D : Set E | ∃ F, D ∈ (a.record F).measured}

/-- The measured output of the prescribed wave. -/
def farField (D : a.domain) : sphere (0:E) 1 → ℂ :=
  (sphere (0:E) 1).restrict D.property.choose

/-- Forward uniqueness shows that taking any solution of the experiment
gives this same function on the observation sphere. -/
theorem farField_eq (D : a.domain) {F : E → ℂ} (h : D.val ∈ (a.record F).measured) :
    a.farField D = (sphere (0:E) 1).restrict F := by
  obtain ⟨_,hD,_,hu,_⟩ := D.property.choose_spec
  obtain ⟨_,_,_,hv,_⟩ := h
  exact restrict_eq_restrict_iff.mpr (hu.forward_pattern hD hv rfl rfl)

theorem mem_measured_iff (D : a.domain) (F : E → ℂ) :
    D.val ∈ (a.record F).measured ↔ a.farField D = (sphere (0:E) 1).restrict F := by
  refine ⟨a.farField_eq D,?_⟩
  intro h
  exact Wave.measured_of_same_data D.property.choose_spec rfl rfl
    (restrict_eq_restrict_iff.mp h.symm)

/-- Every fiber of the forward map is finite, with no common size bound. -/
theorem finite_to_one (hn : 2 ≤ Module.finrank ℝ E) (f : sphere (0:E) 1 → ℂ) :
    {D : a.domain | a.farField D = f}.Finite := by
  let F : E → ℂ := fun x => if hx : x ∈ sphere (0:E) 1 then f ⟨x,hx⟩ else 0
  have he : (sphere (0:E) 1).restrict F = f := by
    funext x
    exact dif_pos x.property
  apply ((a.record F).measured_list hn).1.of_injOn (f:=Subtype.val) _ Subtype.val_injective.injOn
  intro D hD
  exact (a.mem_measured_iff D F).mpr (Eq.trans hD he.symm)

/-- Those members of the first list for which the proposed new experiment
has a solution. No existence theorem on all solids is hidden in the map. -/
def survivors (p : Wave E) (b : Incidence E) := {D : b.domain | D.val ∈ p.measured}

theorem separates {p : Wave E} (hk : a.k = p.k) (he : a.d ∉ p.exceptional) :
    InjOn a.farField (survivors p a) := by
  intro D hD J hJ heq
  apply Subtype.ext
  exact Wave.same_observation hD hJ D.property.choose_spec J.property.choose_spec
    hk hk rfl he (restrict_eq_restrict_iff.mp heq)

/-- The exceptional set is chosen from the first observation alone. -/
theorem all_but_finitely_many (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) :
    ∃ S ⊆ sphere (0:E) 1, S.Finite ∧ ∀ b : Incidence E, b.k = p.k → b.d ∉ S →
      InjOn b.farField (survivors p b) :=
  ⟨p.exceptional,p.exceptional_unit,p.exceptional_finite hn,fun b hk he => b.separates hk he⟩

/-- One can choose the second wave arbitrarily close to the first without
knowing any second observation. -/
theorem adaptive (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) {δ : ℝ} (hδ : 0 < δ) :
    ∃ b : Incidence E, b.k = p.k ∧ 0 < dist b.d p.d ∧ dist b.d p.d < δ ∧
      InjOn b.farField (survivors p b) := by
  obtain ⟨d,hd,hd₀,hd₁,hs⟩ := p.adaptive_second_wave hn hδ
  let b : Incidence E := ⟨p.k,p.positive,d,hd⟩
  refine ⟨b,rfl,hd₀,hd₁,b.separates rfl ?_⟩
  rintro ⟨q,hk,he,ne⟩
  exact ne (hs q hk he)

end Incidence
end Schiffer
