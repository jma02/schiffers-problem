import OneWaveMany
import WaveNestedPair

/-!
# Finite but unbounded ambiguity for a single prescribed plane wave

Each subset of the sites gives an actual open obstacle in the original
class. All those obstacles use restrictions of one total field. The
observation may change when the requested number of sites changes.
-/

open Set Metric OneWave.DiskGeometry
open scoped Classical
noncomputable section

namespace Schiffer

/-- Once two matching obstacles are nested, the smaller obstacle's
total field already solves the problem outside the larger one. -/
theorem Wave.ClassicalField.restrict_to_match {E : Type*} [NormedAddCommGroup E]
    [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] {p : Wave E} {u : E → ℂ}
    {D J : Set E} (hn : 2 ≤ Module.finrank ℝ E) (hD : OpenObstacle D)
    (hu : p.ClassicalField (closure D) u) (hJ : J ∈ p.openList) (sub : D ⊆ J) :
    p.ClassicalField (closure J) u := by
  rcases sub.eq_or_ssubset with rfl|lt
  · exact hu
  obtain ⟨adm,v,hv⟩ := hJ
  have out := compl_subset_compl.mpr (closure_mono sub)
  have zero := (hu.nested hn hD adm lt hv).2.1
  refine ⟨hu.continuous.mono (closure_mono out), hu.regular.mono out,
    fun z hz => zero z ?_, fun z hz => hu.helmholtz z (out hz), hu.outgoing, hu.expansion⟩
  simpa only [frontier,closure_closure,adm.regular,adm.isOpen.interior_eq] using hz

/-- A nonzero, full complex pattern for a prescribed incidence. The list
contains an inclusion copy of the entire power set, including one member
whose field supplies every other member of the copy. -/
theorem problem_one_many (k : ℝ) (hk : 0 < k) (d : ℂ) (hd : ‖d‖ = 1)
    (q : ℕ) (hq : 0 < q) :
    ∃ (F u : ℂ → ℂ) (U : Set (Fin q) ↪o Set ℂ),
      let p : Wave ℂ := ⟨k,hk,d,hd,F⟩
      (∀ t, OpenObstacle (U t) ∧ p.ClassicalField (closure (U t)) u) ∧
      (∃ w, ‖w‖ = 1 ∧ F w ≠ 0) ∧ p.openList.Finite ∧ 2^q ≤ p.openList.ncard := by
  let θ := (-d).arg
  have hn : -d ≠ 0 := norm_ne_zero_iff.mp (by rw [norm_neg,hd]; norm_num)
  have he : -polar 1 θ = d := by
    have h : polar 1 θ = -d := by
      apply Complex.ext <;> simp [polar,θ,Complex.cos_arg hn,Complex.sin_arg (-d),norm_neg,hd]
    rw [h,neg_neg]
  obtain ⟨F,U,mem⟩ := OneWave.Many.coupled_order q hq θ k hk
  let p := OneWave.Scale.wave (experiment θ F) k hk
  have wave : (⟨k,hk,d,hd,p.F⟩ : Wave ℂ) = p := by
    have freq : p.k = k := by simp [p, OneWave.Scale.wave,experiment]
    have dir : p.d = d := he
    generalize p = r at freq dir ⊢
    obtain ⟨k',hk',d',hd',F'⟩ := r
    obtain rfl : k' = k := freq
    obtain rfl : d' = d := dir
    rfl
  have dim : 2 ≤ Module.finrank ℝ ℂ := by rw [Complex.finrank_real_complex]
  have hf := p.openList_finite dim
  obtain ⟨hD,u,hu⟩ := mem ∅
  refine ⟨p.F,u,U,?_⟩
  dsimp only
  rw [wave]
  refine ⟨fun t => ⟨(mem t).1,hu.restrict_to_match dim hD (mem t) (U.monotone (empty_subset t))⟩,
    ?_,hf,?_⟩
  · by_contra! hz
    have hh := p.measured_subset (Wave.closure_mem_measured dim (mem ∅))
    exact (show p.candidates.Nonempty from ⟨_,hh⟩).ne_empty (p.candidates_empty_of_zero dim hz)
  · obtain ⟨V,inj,sub⟩ := OneWave.Many.bool_family_of_order U mem
    have count := ncard_le_ncard (show range V ⊆ p.openList from range_subset_iff.mpr sub) hf
    rwa [ncard_range_of_injective inj,Nat.card_eq_fintype_card,Fintype.card_fun,Fintype.card_bool,
      Fintype.card_fin] at count

/-- There is no finite upper bound depending only on the incident wave. -/
theorem problem_one_unbounded (k : ℝ) (hk : 0 < k) (d : ℂ) (hd : ‖d‖ = 1) (n : ℕ) :
    ∃ F : ℂ → ℂ, let p : Wave ℂ := ⟨k,hk,d,hd,F⟩
      (∃ w, ‖w‖ = 1 ∧ F w ≠ 0) ∧ p.openList.Finite ∧ n < p.openList.ncard := by
  obtain ⟨F,_,_,_,nz,fin,many⟩ := problem_one_many k hk d hd (n+1) (Nat.succ_pos _)
  exact ⟨F,nz,fin,(Nat.lt_succ_self n).trans ((n+1).lt_two_pow_self.trans_le many)⟩

/-- A statement about the forward map itself, with no choice of extension
of a measurement off the observation circle. -/
theorem Incidence.unbounded_fibers (a : Incidence ℂ) (n : ℕ) :
    ∃ f : sphere (0:ℂ) 1 → ℂ, f ≠ 0 ∧ {D : a.domain | a.farField D = f}.Finite ∧
      n < {D : a.domain | a.farField D = f}.ncard := by
  obtain ⟨F,⟨w,hw,nz⟩,_,many⟩ := problem_one_unbounded a.k a.positive a.d a.unit n
  have dim : 2 ≤ Module.finrank ℝ ℂ := by rw [Complex.finrank_real_complex]
  let f := (sphere (0:ℂ) 1).restrict F
  have fin := a.finite_to_one dim f
  refine ⟨f,fun h => nz (congrFun h ⟨w,mem_sphere_zero_iff_norm.mpr hw⟩),fin,
    many.trans_le ?_⟩
  let J (D : a.domain) := interior D.val
  have sub : (a.record F).openList ⊆ J '' {D : a.domain | a.farField D = f} := by
    intro D hD
    have hd := Wave.closure_mem_measured dim hD
    let x : a.domain := ⟨closure D,F,hd⟩
    exact ⟨x,a.farField_eq x hd,hD.1.regular⟩
  exact (ncard_le_ncard sub (fin.image J)).trans (ncard_image_le (f:=J) fin)

end Schiffer
