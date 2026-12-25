import Mathlib.Data.Real.Sqrt
import Mathlib.Data.Finset.Max
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith

/-!
# A simultaneous set of exceptional frequencies

The window selection is independent of the incident directions and
thresholds. The analytic input is a finite spectral measure, a total
mass bound, and a lower bound for the mass of each bad window. None
of the scattering estimates that supply these inputs are assumed to
be formalized by this module.
-/

open Finset
open scoped Classical
noncomputable section

namespace Schiffer.Frequency

/-- Stop when the running mass reaches t, keep that atom, discard the
prefix and repeat. All closed intervals of mass at least t are hit. -/
theorem interval_selection (S : Finset ℝ) (w : ℝ → ℝ) (t : ℝ)
    (ht : 0 < t) (hw : ∀ x ∈ S, 0 ≤ w x) :
    ∃ L : Finset ℝ, L ⊆ S ∧ (L.card : ℝ) * t ≤ ∑ x ∈ S, w x ∧
      ∀ a b : ℝ, t ≤ ∑ x ∈ S with a ≤ x ∧ x ≤ b, w x → ∃ y ∈ L, a ≤ y ∧ y ≤ b := by
  induction S using Finset.strongInductionOn with
  | _ S ih =>
    have massmono {V W : Finset ℝ} (sub : V ⊆ W) (inS : W ⊆ S) :
        ∑ x ∈ V, w x ≤ ∑ x ∈ W, w x :=
      sum_le_sum_of_subset_of_nonneg sub fun x hx _ => hw x (inS hx)
    by_cases full : t ≤ ∑ x ∈ S, w x
    case neg =>
      refine ⟨∅,empty_subset _,by simpa using sum_nonneg hw,?_⟩
      intro a b hab
      exact False.elim (full (hab.trans (massmono (filter_subset _ _) (Subset.refl S))))
    have hs : S.Nonempty := by
      rcases S.eq_empty_or_nonempty with he | hne
      · exact False.elim (ht.not_ge (by simpa [he] using full))
      · exact hne
    let heavy := S.filter (fun y => t ≤ ∑ x ∈ S with x ≤ y, w x)
    have hn : heavy.Nonempty := by
      have eq : S.filter (fun x => x ≤ S.max' hs) = S :=
        filter_true_of_mem fun x hx => le_max' S x hx
      exact ⟨S.max' hs,mem_filter.mpr ⟨S.max'_mem hs,by rwa [eq]⟩⟩
    let z := heavy.min' hn
    obtain ⟨hz,hp⟩ := mem_filter.mp (heavy.min'_mem hn)
    let R := S.filter (fun x => ¬ x ≤ z)
    have sr : R ⊆ S := filter_subset _ _
    have lt : R ⊂ S := ⟨sr,fun h => (mem_filter.mp (h hz)).2 le_rfl⟩
    obtain ⟨L,hl,hcount,hit⟩ := ih R lt (fun x hx => hw x (sr hx))
    refine ⟨insert z L,insert_subset hz (hl.trans sr),?_,?_⟩
    · have hi : ((insert z L).card : ℝ) ≤ L.card + (1:ℝ) := by
        exact_mod_cast card_insert_le z L
      have split : (∑ x ∈ S with x ≤ z, w x) + (∑ x ∈ R, w x) = ∑ x ∈ S, w x :=
        sum_filter_add_sum_filter_not S (fun x => x ≤ z) w
      change t ≤ ∑ x ∈ S with x ≤ z, w x at hp
      apply (mul_le_mul_of_nonneg_right hi ht.le).trans
      rw [add_mul,one_mul]
      linarith
    intro a b hab
    let V := S.filter (fun x => a ≤ x ∧ x ≤ b)
    have hv : V.Nonempty := by
      change t ≤ ∑ x ∈ V, w x at hab
      rcases V.eq_empty_or_nonempty with he | hne
      · exact False.elim (ht.not_ge (by simpa [he] using hab))
      · exact hne
    let y := V.max' hv
    obtain ⟨hy,_,hyb⟩ := mem_filter.mp (V.max'_mem hv)
    have hzy : z ≤ y := by
      have sub : V ⊆ S.filter (fun x => x ≤ y) :=
        fun x hx => mem_filter.mpr ⟨(mem_filter.mp hx).1,le_max' V x hx⟩
      exact min'_le heavy y (mem_filter.mpr ⟨hy,
        hab.trans (massmono sub (filter_subset _ _))⟩)
    by_cases ha : a ≤ z
    · exact ⟨z,mem_insert_self _ _,ha,hzy.trans hyb⟩
    have sub : V ⊆ R.filter (fun x => a ≤ x ∧ x ≤ b) := by
      intro x hx
      obtain ⟨hxs,hsides⟩ := mem_filter.mp hx
      exact mem_filter.mpr ⟨mem_filter.mpr ⟨hxs,fun hz' => ha (hsides.1.trans hz')⟩,hsides⟩
    obtain ⟨v,hlv,hv'⟩ := hit a b
      (hab.trans (massmono sub ((filter_subset _ _).trans sr)))
    exact ⟨v,mem_insert_of_mem hlv,hv'⟩

/-- Energies are the atoms, with multiplicities already included in
their weights. One choice works for all k and all error tolerances.
The mass hypotheses are exactly where the analytic argument enters. -/
theorem simultaneous_centers (S : Finset ℝ) (w : ℝ → ℝ) (B K : ℝ)
    (hK : 0 < K) (hw : ∀ x ∈ S, 0 ≤ w x) (hn : ∀ x ∈ S, 0 ≤ x)
    (htotal : ∑ x ∈ S, w x ≤ 36 * B^2) :
    ∃ L : Finset ℝ, L ⊆ S ∧ (L.card : ℝ) ≤ 144 * B^2 ∧
      ∀ k ε : ℝ, K ≤ k → 0 ≤ ε →
        1/4 ≤ ∑ x ∈ S with k^2 - 64*K^2*ε ≤ x ∧ x ≤ k^2 + 64*K^2*ε, w x →
          ∃ x ∈ L, |k - Real.sqrt x| ≤ 64*K*ε := by
  obtain ⟨L,sub,le,h⟩ := interval_selection S w (1/4) (by norm_num) hw
  refine ⟨L,sub,by linarith,?_⟩
  intro k ε hk he hmass
  obtain ⟨x,hx,lo,hi⟩ := h _ _ hmass
  have hsq := Real.sq_sqrt (hn x (sub hx))
  have pos : 0 < k + Real.sqrt x := by linarith [Real.sqrt_nonneg x]
  have ha : 64*K*ε * K ≤ 64*K*ε * (k + Real.sqrt x) :=
    mul_le_mul_of_nonneg_left (by linarith [Real.sqrt_nonneg x])
      (mul_nonneg (mul_nonneg (by norm_num) hK.le) he)
  refine ⟨x,hx,abs_le.mpr ⟨?_,?_⟩⟩
  · apply le_of_mul_le_mul_right _ pos
    nlinarith
  · apply le_of_mul_le_mul_right _ pos
    nlinarith

end Schiffer.Frequency
