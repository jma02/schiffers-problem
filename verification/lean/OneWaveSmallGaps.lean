import OneWaveInstallData

/-! # A cover of the whole changeable region by small, separated pieces

The outside disks occur in both extreme choices. Only the central sites
can occur in the difference. The radius estimate is local to each site
and places no bound on distances between the sites.
-/

open Set Metric Schiffer
open scoped Classical
noncomputable section

namespace OneWave.Many
open DiskGeometry Observation Derivative

def SmallGaps {q : ℕ} (k : ℝ) (V : Set (Fin q) ↪o Set ℂ) : Prop :=
  ∃ W : Fin q → Set ℂ, (∀ i, IsCompact (W i)) ∧
    (Pairwise fun i j => Disjoint (W i) (W j)) ∧
    (∀ i, ∃ c, W i ⊆ closedBall c (4/k)) ∧
    V univ \ closure (V ∅) ⊆ ⋃ i, W i

theorem InstallData.smallGaps {q : ℕ} {L h B a : ℝ} {s : Fin q → ℂ} {S : Configuration B}
    {C : Inputs q} {p : Fin q → Regular L} {w : ℂ → ℂ}
    (d : InstallData (h:=h) a s S C p w) {r : ℝ}
    (upper : ∀ i, (d.walls i).W ⊆ closedBall (0:ℂ) r) (low : r < 4)
    (k : ℝ) (hk : 0 < k) (V : Set (Fin q) ↪o Set ℂ)
    (mat : ∀ t, closure (V t) = (Scale.dilation k hk) ⁻¹'
      material S (⋃ i, if i ∈ t then d.outer i else d.inner i)) : SmallGaps k V := by
  let e := (Scale.dilation k hk).toHomeomorph
  let W (i : Fin q) := e ⁻¹' d.outer i
  refine ⟨W,fun i => e.isCompact_preimage.mpr (d.outer_piece i).compact,
    fun _ _ hij => (d.outer_apart hij).preimage e,?_,?_⟩
  · intro i
    refine ⟨k⁻¹ • s i,?_⟩
    rw [←Scale.pull_disk hk]
    apply preimage_mono (f:=e)
    intro z hz
    rw [mem_closedBall,dist_eq_norm]
    exact (mem_closedBall_zero_iff.mp (upper i hz)).trans low.le
  · rintro x ⟨hx,hb⟩
    have top : x ∈ closure (V univ) := subset_closure hx
    rw [mat] at top hb
    simp only [mem_univ,if_true,mem_preimage,material,mem_union,mem_iUnion] at top
    rcases top with ⟨i,hi⟩|remote
    · exact mem_iUnion.mpr ⟨i,hi⟩
    · exact (hb (Or.inr remote)).elim

end OneWave.Many
