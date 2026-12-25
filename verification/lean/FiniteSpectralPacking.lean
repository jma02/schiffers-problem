import Mathlib.Data.Finset.Max
import Mathlib.Data.Finset.Powerset
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith

/-!
# Packing and hitting spectral windows

The atoms carry their usual real order. A window is a nonempty subset
containing every atom between any two of its members. The greedy proof
selects the smallest right endpoint and discards every window that it hits.
-/

open Finset
open scoped Classical
noncomputable section

namespace Schiffer.Frequency

/-- A nonempty interval in the order induced on the finite spectrum. -/
structure IsSpectralWindow (S I : Finset ℝ) : Prop where
  nonempty : I.Nonempty
  subset : I ⊆ S
  between : ∀ {a x b : ℝ}, a ∈ I → b ∈ I → x ∈ S → a ≤ x → x ≤ b → x ∈ I

/-- The hitting and disjoint-packing certificates have the same cardinality. -/
theorem spectral_packing_selection (S : Finset ℝ) (H : Finset (Finset ℝ))
    (hH : ∀ I ∈ H, IsSpectralWindow S I) :
    ∃ (L : Finset ℝ) (W : Finset (Finset ℝ)), L ⊆ S ∧ W ⊆ H ∧
      (∀ I ∈ H, ∃ x ∈ L, x ∈ I) ∧ (W : Set (Finset ℝ)).Pairwise Disjoint ∧
      W.card = L.card := by
  induction H using Finset.strongInductionOn generalizing S with
  | _ H ih =>
    rcases H.eq_empty_or_nonempty with h | h
    · subst H
      exact ⟨∅, ∅, by simp, by simp, by simp, by simp, rfl⟩
    let last (I : Finset ℝ) := if hi : I.Nonempty then I.max' hi else 0
    have last_eq {I : Finset ℝ} (hi : I ∈ H) : last I = I.max' (hH I hi).nonempty :=
      dif_pos (hH I hi).nonempty
    obtain ⟨A, hA, hmin⟩ := H.exists_min_image last h
    let x := last A
    have hxA : x ∈ A := by simpa [x, last_eq hA] using A.max'_mem (hH A hA).nonempty
    have hxS := (hH A hA).subset hxA
    let R := H.filter (fun I => x ∉ I)
    have hR : R ⊆ H := filter_subset _ _
    have hproper : R ⊂ H := ⟨hR, fun hsub => (mem_filter.mp (hsub hA)).2 hxA⟩
    have hwin : ∀ I ∈ R, IsSpectralWindow (S.erase x) I := by
      intro I hi
      obtain ⟨hiH, hmiss⟩ := mem_filter.mp hi
      obtain ⟨hne, hsub, hbetween⟩ := hH I hiH
      refine ⟨hne, ?_, fun ha hb hy => hbetween ha hb (mem_of_mem_erase hy)⟩
      intro y hy
      exact mem_erase.mpr ⟨fun heq => hmiss (heq ▸ hy), hsub hy⟩
    obtain ⟨L, W, hL, hW, hhit, hdisj, hcard⟩ := ih R hproper (S.erase x) hwin
    have hxL : x ∉ L := fun hx => (mem_erase.mp (hL hx)).1 rfl
    have hAW : A ∉ W := fun ha => (mem_filter.mp (hW ha)).2 hxA
    refine ⟨insert x L, insert A W, insert_subset hxS (hL.trans (erase_subset _ _)),
      insert_subset hA (hW.trans hR), ?_, ?_, by simp [hxL, hAW, hcard]⟩
    · intro I hi
      by_cases hx : x ∈ I
      · exact ⟨x, mem_insert_self _ _, hx⟩
      · obtain ⟨y, hyL, hyI⟩ := hhit I (mem_filter.mpr ⟨hi, hx⟩)
        exact ⟨y, mem_insert_of_mem hyL, hyI⟩
    · rw [coe_insert]
      apply hdisj.insert_of_symmetric symmetric_disjoint
      intro I hi _
      obtain ⟨hiH, hmiss⟩ := mem_filter.mp (hW hi)
      apply Finset.disjoint_left.mpr
      intro y hyA hyI
      have hyx : y ≤ x := by simpa [x, last_eq hA] using le_max' A y hyA
      have hxi : x ≤ I.max' (hH I hiH).nonempty := by
        simpa only [x, last_eq hiH] using hmin I hiH
      exact hmiss ((hH I hiH).between hyI (I.max'_mem _) hxS hyx hxi)

/-- Every hitting set has at least one distinct point per disjoint window. -/
theorem spectral_packing_le_hitting (L : Finset ℝ) (W : Finset (Finset ℝ))
    (hhit : ∀ I ∈ W, ∃ x ∈ L, x ∈ I)
    (hdisj : (W : Set (Finset ℝ)).Pairwise Disjoint) : W.card ≤ L.card := by
  let f (I : Finset ℝ) := if hi : I ∈ W then (hhit I hi).choose else 0
  have hf {I : Finset ℝ} (hi : I ∈ W) : f I ∈ L ∧ f I ∈ I := by
    simpa [f, hi] using (hhit I hi).choose_spec
  apply card_le_card_of_injOn f (fun _ hi => (hf hi).1)
  intro I hi J hj heq
  by_contra hne
  exact Finset.disjoint_left.mp (hdisj hi hj hne) (hf hi).2 (heq ▸ (hf hj).2)

/-- A uniform cap on disjoint windows gives one hitting set of that size. -/
theorem spectral_hitting_of_packing_cap (S : Finset ℝ) (H : Finset (Finset ℝ))
    (c : ℕ) (hH : ∀ I ∈ H, IsSpectralWindow S I)
    (hcap : ∀ W ⊆ H, (W : Set (Finset ℝ)).Pairwise Disjoint → W.card ≤ c) :
    ∃ L ⊆ S, L.card ≤ c ∧ ∀ I ∈ H, ∃ x ∈ L, x ∈ I := by
  obtain ⟨L, W, hL, hW, hhit, hdisj, hcard⟩ := spectral_packing_selection S H hH
  exact ⟨L, hL, hcard ▸ hcap W hW hdisj, hhit⟩

/-- The atoms in a closed energy window. -/
def spectralEnergyWindow (S : Finset ℝ) (K k ε : ℝ) : Finset ℝ :=
  S.filter fun x => k^2 - 64*K^2*ε ≤ x ∧ x ≤ k^2 + 64*K^2*ε

theorem spectralEnergyWindow_isWindow (S : Finset ℝ) (K k ε : ℝ)
    (h : (spectralEnergyWindow S K k ε).Nonempty) :
    IsSpectralWindow S (spectralEnergyWindow S K k ε) := by
  refine ⟨h, filter_subset _ _, ?_⟩
  intro a x b ha hb hx hax hxb
  exact mem_filter.mpr ⟨hx, (mem_filter.mp ha).2.1.trans hax, hxb.trans (mem_filter.mp hb).2.2⟩

theorem sqrt_distance_of_spectralEnergyWindow {S : Finset ℝ} {K k ε x : ℝ}
    (hK : 0 < K) (hk : K ≤ k) (he : 0 ≤ ε) (hx : 0 ≤ x)
    (hmem : x ∈ spectralEnergyWindow S K k ε) : |k - Real.sqrt x| ≤ 64*K*ε := by
  obtain ⟨_, lo, hi⟩ := mem_filter.mp hmem
  have hsq := Real.sq_sqrt hx
  have pos : 0 < k + Real.sqrt x := by linarith [Real.sqrt_nonneg x]
  have ha : 64*K*ε * K ≤ 64*K*ε * (k + Real.sqrt x) :=
    mul_le_mul_of_nonneg_left (by linarith [Real.sqrt_nonneg x])
      (mul_nonneg (mul_nonneg (by norm_num) hK.le) he)
  refine abs_le.mpr ⟨?_, ?_⟩
  · apply le_of_mul_le_mul_right _ pos
    nlinarith
  · apply le_of_mul_le_mul_right _ pos
    nlinarith

/-- One finite set of eigenvalues works for every bad pair. The set of
bad pairs may be infinite, since its traces form a subfamily of the finite
powerset of the spectrum. The analytic inputs are nonemptiness of the
bad windows and a cap on how many can have pairwise disjoint traces. -/
theorem simultaneous_centers_of_packing (S : Finset ℝ) (K : ℝ) (bad : Set (ℝ × ℝ))
    (c : ℕ) (hK : 0 < K) (hn : ∀ x ∈ S, 0 ≤ x)
    (hbad : ∀ p ∈ bad, K ≤ p.1 ∧ 0 ≤ p.2 ∧ (spectralEnergyWindow S K p.1 p.2).Nonempty)
    (hcap : ∀ W : Finset (Finset ℝ),
      (∀ I ∈ W, ∃ p ∈ bad, I = spectralEnergyWindow S K p.1 p.2) →
      (W : Set (Finset ℝ)).Pairwise Disjoint → W.card ≤ c) :
    ∃ L ⊆ S, L.card ≤ c ∧ ∀ p ∈ bad, ∃ x ∈ L, |p.1 - Real.sqrt x| ≤ 64*K*p.2 := by
  let H := S.powerset.filter (fun I => ∃ p ∈ bad, I = spectralEnergyWindow S K p.1 p.2)
  have hwin : ∀ I ∈ H, IsSpectralWindow S I := by
    intro I hi
    obtain ⟨p, hp, rfl⟩ := (mem_filter.mp hi).2
    exact spectralEnergyWindow_isWindow S K _ _ (hbad p hp).2.2
  obtain ⟨L, hL, hcount, hhit⟩ := spectral_hitting_of_packing_cap S H c hwin
    (fun W hW => hcap W (fun I hi => (mem_filter.mp (hW hi)).2))
  refine ⟨L, hL, hcount, ?_⟩
  intro p hp
  have hi : spectralEnergyWindow S K p.1 p.2 ∈ H :=
    mem_filter.mpr ⟨mem_powerset.mpr (filter_subset _ _), p, hp, rfl⟩
  obtain ⟨x, hxL, hx⟩ := hhit _ hi
  exact ⟨x, hxL, sqrt_distance_of_spectralEnergyWindow hK (hbad p hp).1 (hbad p hp).2.1
    (hn x (hL hxL)) hx⟩

end Schiffer.Frequency
