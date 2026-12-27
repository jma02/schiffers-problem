import OneWaveDiskInstallation
import ProblemOneMany

/-! # Exact open-obstacle fibers at a prescribed incidence -/

open Set Metric OneWave.DiskGeometry
open scoped Classical
noncomputable section

namespace Schiffer

/-- A Boolean installation at every incident angle gives an exact fiber for
any prescribed direction and positive wavenumber. All members share one
physical field, and each omitted site contributes one bounded chamber. -/
theorem problem_one_exact_of_angle (k : ℝ) (hk : 0 < k) (d : ℂ) (hd : ‖d‖ = 1)
    (q : ℕ) (all : ∀ a : ℝ, ∃ G, OneWave.Many.ExactCube q
      (OneWave.Scale.wave (OneWave.DiskGeometry.experiment a G) k hk)) :
    ∃ (F u : ℂ → ℂ) (U : Set (Fin q) ↪o Set ℂ),
      let p : Wave ℂ := ⟨k,hk,d,hd,F⟩
      (∀ t, OpenObstacle (U t) ∧ p.ClassicalField (closure (U t)) u ∧
        ∀ x ∈ frontier (closure (U t)), AnalyticWall (closure (U t)) x) ∧
      (∃ w, ‖w‖ = 1 ∧ F w ≠ 0) ∧ p.openList.Finite ∧ p.openList = range U ∧
      p.openList.ncard = 2^q ∧ Wave.boundedChambers (closure (U univ)) u = ∅ ∧
      OneWave.Many.SmallGaps p.k U ∧ OneWave.Many.SharedWall U ∧
      (∀ J v, IsCompact J → IsPreconnected Jᶜ → p.Solves J v →
        ∃ t, interior J = U t ∧ v = (closure (U t))ᶜ.indicator u) ∧
      ∀ t, {D ∈ p.openList | D ⊆ U t} = U '' (𝒫 t) ∧
        {D ∈ p.openList | D ⊆ U t}.ncard = 2^t.ncard ∧
        (Wave.boundedChambers (closure (U t)) u).ncard = q - t.ncard := by
  let a := (-d).arg
  have hd' : -d ≠ 0 := norm_ne_zero_iff.mp (by simp [hd])
  have dir : -polar 1 a = d := by
    have e : polar 1 a = -d := by
      apply Complex.ext <;> simp [polar,a,Complex.cos_arg hd',Complex.sin_arg (-d),norm_neg,hd]
    rw [e,neg_neg]
  obtain ⟨G,U,u,fields,exhausted,empty,list,count,gaps,wall,compact⟩ := all a
  let p := OneWave.Scale.wave (experiment a G) k hk
  have eq : (⟨k,hk,d,hd,p.F⟩ : Wave ℂ) = p := by
    have freq : p.k = k := by simp [p,OneWave.Scale.wave,experiment]
    have direction : p.d = d := dir
    generalize p = z at freq direction ⊢
    obtain ⟨_,_,_,_,_⟩ := z
    cases freq
    cases direction
    rfl
  have dim : 2 ≤ Module.finrank ℝ ℂ := by rw [Complex.finrank_real_complex]
  have member (t : Set (Fin q)) : U t ∈ p.openList := ⟨(fields t).1,u,(fields t).2.1⟩
  have nz : ∃ w, ‖w‖ = 1 ∧ p.F w ≠ 0 := by
    by_contra! zero
    have measured := p.measured_subset (Wave.closure_mem_measured dim (member ∅))
    exact (show p.candidates.Nonempty from ⟨_,measured⟩).ne_empty (p.candidates_empty_of_zero dim zero)
  refine ⟨p.F,u,U,?_⟩
  dsimp only
  rw [eq]
  refine ⟨fields,nz,list.symm ▸ finite_range U,list,count,empty,?_,wall,compact,?_⟩
  · simpa only [OneWave.Scale.wave,experiment,mul_one] using gaps
  intro t
  have interval : {D ∈ p.openList | D ⊆ U t} = U '' (𝒫 t) := by
    ext D
    constructor
    · rintro ⟨mem,sub⟩
      obtain ⟨s,rfl⟩ := list ▸ mem
      exact ⟨s,U.le_iff_le.mp sub,rfl⟩
    · rintro ⟨s,hs,rfl⟩
      exact ⟨member s,U.monotone hs⟩
  refine ⟨interval,by rw [interval,ncard_image_of_injective _ U.injective,ncard_powerset],?_⟩
  obtain ⟨H,conn,nonzero,fluid,cover⟩ := exhausted.2
  simpa only [empty,ncard_empty,Nat.add_zero] using Wave.boolean_chamber_exact dim U u
    (fun s => (fields s).1) (fun s => (fields s).2.1) H conn nonzero fluid cover t

end Schiffer
