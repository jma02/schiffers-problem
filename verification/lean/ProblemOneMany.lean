import OneWaveMany
import WaveNestedPair
import OneWaveChamberExact
import OneWaveExteriorTest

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

/-- Every candidate contained in the constructed top is accounted for.
Within this family filling one more site removes exactly one chamber.
The final clause gives a sufficient condition for global exhaustion. -/
theorem problem_one_below (k : ℝ) (hk : 0 < k) (d : ℂ) (hd : ‖d‖ = 1)
    (q : ℕ) (hq : 0 < q) :
    ∃ (F u : ℂ → ℂ) (U : Set (Fin q) ↪o Set ℂ),
      let p : Wave ℂ := ⟨k,hk,d,hd,F⟩
      (∀ t, OpenObstacle (U t) ∧ p.ClassicalField (closure (U t)) u ∧
        ∀ x ∈ frontier (closure (U t)), AnalyticWall (closure (U t)) x) ∧
      (∃ w, ‖w‖ = 1 ∧ F w ≠ 0) ∧ p.openList.Finite ∧ 2^q ≤ p.openList.ncard ∧
      (∀ t, {D ∈ p.openList | D ⊆ U t} = U '' (𝒫 t) ∧
        {D ∈ p.openList | D ⊆ U t}.ncard = 2^t.ncard ∧
        (Wave.boundedChambers (closure (U t)) u).ncard =
          q - t.ncard + (Wave.boundedChambers (closure (U univ)) u).ncard) ∧
      (Wave.boundedChambers (closure (U univ)) u = ∅ →
        p.openList = range U ∧ p.openList.ncard = 2^q) := by
  let θ := (-d).arg
  have hn : -d ≠ 0 := norm_ne_zero_iff.mp (by rw [norm_neg,hd]; norm_num)
  have he : -polar 1 θ = d := by
    have h : polar 1 θ = -d := by
      apply Complex.ext <;> simp [polar,θ,Complex.cos_arg hn,Complex.sin_arg (-d),norm_neg,hd]
    rw [h,neg_neg]
  obtain ⟨F,U,u,fields,exhaust,H,conn,nz,fluid,cover⟩ := OneWave.Many.coupled_order q hq θ k hk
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
  have obs (t) := (fields t).1
  have classicalSol (t) : p.ClassicalField (closure (U t)) u := (fields t).2.1
  have mem (t) : U t ∈ p.openList := ⟨obs t,u,classicalSol t⟩
  have interval (t : Set (Fin q)) : {D ∈ p.openList | D ⊆ U t} = U '' (𝒫 t) := by
    ext D
    constructor
    · rintro ⟨hm,hs⟩
      obtain ⟨s,rfl⟩ := exhaust D hm (hs.trans (U.monotone (subset_univ t)))
      exact ⟨s,U.le_iff_le.mp hs,rfl⟩
    · rintro ⟨s,hs,rfl⟩
      exact ⟨mem s,U.monotone hs⟩
  have count (t : Set (Fin q)) : {D ∈ p.openList | D ⊆ U t}.ncard = 2^t.ncard := by
    rw [interval,ncard_image_of_injective _ U.injective,ncard_powerset]
  have top := count univ
  rw [ncard_univ,Nat.card_fin] at top
  refine ⟨p.F,u,U,?_⟩
  dsimp only
  rw [wave]
  refine ⟨fields,?_,hf,?_,fun t => ⟨interval t,count t,
    Wave.boolean_chamber_exact dim U u obs classicalSol H conn nz fluid cover t⟩,?_⟩
  · by_contra! hz
    have hh := p.measured_subset (Wave.closure_mem_measured dim (mem ∅))
    exact (show p.candidates.Nonempty from ⟨_,hh⟩).ne_empty (p.candidates_empty_of_zero dim hz)
  · rw [← top]
    exact ncard_le_ncard (fun _ h => h.1) hf
  · intro empty
    have greatest := (classicalSol univ).greatest_of_no_boundedChambers dim (obs univ) empty
    have all : p.openList = {D ∈ p.openList | D ⊆ U univ} :=
      Subset.antisymm (fun _ hd => ⟨hd,greatest.2 hd⟩) fun _ hd => hd.1
    rw [all,top]
    exact ⟨by rw [interval, powerset_univ, image_univ],rfl⟩

/-- A nonzero, full complex pattern for a prescribed incidence. The list
contains an inclusion copy of the entire power set, including one member
whose field supplies every other member of the copy. -/
theorem problem_one_many (k : ℝ) (hk : 0 < k) (d : ℂ) (hd : ‖d‖ = 1)
    (q : ℕ) (hq : 0 < q) :
    ∃ (F u : ℂ → ℂ) (U : Set (Fin q) ↪o Set ℂ),
      let p : Wave ℂ := ⟨k,hk,d,hd,F⟩
      (∀ t, OpenObstacle (U t) ∧ p.ClassicalField (closure (U t)) u) ∧
      (∃ w, ‖w‖ = 1 ∧ F w ≠ 0) ∧ p.openList.Finite ∧ 2^q ≤ p.openList.ncard := by
  obtain ⟨F,u,U,fields,nz,finite,many,_⟩ := problem_one_below k hk d hd q hq
  exact ⟨F,u,U,fun t => ⟨(fields t).1,(fields t).2.1⟩,nz,finite,many⟩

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
