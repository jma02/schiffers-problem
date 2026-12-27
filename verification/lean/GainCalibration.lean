import Mathlib.Analysis.Complex.Basic
import Mathlib.Data.Set.Finite.Lattice

/-!
# What is lost under a common complex multiplier?

The observation at every receiver is multiplied by the same nonzero complex
number. Ratios to a nonzero receiver determine the resulting equivalence
class. For a calibrated finite-to-one map, finiteness of that class is
equivalent to finiteness of the possible multipliers.
-/

open Set
noncomputable section
namespace Schiffer.Gain

variable {X Ω : Type*} (P : X → Ω → ℂ) (F : Ω → ℂ)

def explanations : Set (X × ℂ) :=
  {z | z.2 ≠ 0 ∧ ∀ θ, z.2 * P z.1 θ = F θ}

def multipliers : Set ℂ := Prod.snd '' explanations P F

def ratios (o : Ω) : Set X :=
  {x | P x o ≠ 0 ∧ ∀ θ, P x θ / P x o = F θ / F o}

variable {P F} {o : Ω}

theorem explain_iff (ho : F o ≠ 0) (x : X) (a : ℂ) :
    (x,a) ∈ explanations P F ↔ x ∈ ratios P F o ∧ a = F o / P x o := by
  change (a ≠ 0 ∧ ∀ θ, a * P x θ = F θ) ↔ _
  constructor
  · rintro ⟨_,eq⟩
    have hx : P x o ≠ 0 := fun h => ho (by rw [← eq o,h,mul_zero])
    refine ⟨⟨hx,fun θ => (div_eq_div_iff hx ho).mpr ?_⟩,(eq_div_iff hx).mpr (eq o)⟩
    rw [← eq o,← eq θ]
    ring
  · rintro ⟨⟨hx,e⟩,rfl⟩
    refine ⟨div_ne_zero ho hx,fun θ => ?_⟩
    rw [div_mul_eq_mul_div,div_eq_iff hx,mul_comm (F o)]
    exact (div_eq_div_iff hx ho).mp (e θ)

theorem fst_explanations (P : X → Ω → ℂ) (ho : F o ≠ 0) :
    Prod.fst '' explanations P F = ratios P F o := by
  ext x
  constructor
  · rintro ⟨⟨z,a⟩,h,rfl⟩
    exact ((explain_iff ho _ _).mp h).1
  · intro hx
    exact ⟨(x,F o / P x o),(explain_iff ho _ _).mpr ⟨hx,rfl⟩,rfl⟩

theorem finite_explanations_iff_ratios (P : X → Ω → ℂ) (ho : F o ≠ 0) :
    (explanations P F).Finite ↔ (ratios P F o).Finite := by
  constructor
  · intro h
    rw [← fst_explanations P ho]
    exact h.image _
  · intro h
    apply (h.image (fun x => (x,F o / P x o))).subset
    rintro ⟨x,a⟩ hxa
    obtain ⟨hx,rfl⟩ := (explain_iff ho _ _).mp hxa
    exact ⟨x,hx,rfl⟩

theorem finite_explanations_iff_multipliers
    (calibrated : ∀ f, {x | P x = f}.Finite) (F : Ω → ℂ) :
    (explanations P F).Finite ↔ (multipliers P F).Finite := by
  refine ⟨fun h => h.image Prod.snd,fun h => ?_⟩
  let fiber (a : ℂ) := (fun x : X => (x,a)) '' {x | P x = fun θ => F θ / a}
  have small (a : ℂ) : (fiber a).Finite := (calibrated _).image _
  apply (h.biUnion (t := fiber) (fun a _ => small a)).subset
  rintro ⟨x,a⟩ hxa
  refine mem_iUnion₂.mpr ⟨a,⟨(x,a),hxa,rfl⟩,x,?_,rfl⟩
  change P x = fun θ => F θ / a
  funext θ
  exact (eq_div_iff hxa.1).mpr ((mul_comm _ _).trans (hxa.2 θ))

theorem finite_ratios_iff_multipliers (calibrated : ∀ f, {x | P x = f}.Finite)
    (ho : F o ≠ 0) :
    (ratios P F o).Finite ↔ (multipliers P F).Finite :=
  (finite_explanations_iff_ratios P ho).symm.trans
    (finite_explanations_iff_multipliers calibrated F)

end Schiffer.Gain
