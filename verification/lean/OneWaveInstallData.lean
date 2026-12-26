import OneWaveInstallExact
import OneWaveManyInstall
import OneWaveManyArray
import OneWaveCounterexample

/-! # Physical installation of specified fitted walls in a finite disk array -/

open Set Metric Topology Schiffer
open scoped Classical
noncomputable section

namespace OneWave.Many
open DiskGeometry Observation Derivative

/-- Local material witnesses for a zero pair. Supplying these directly preserves
any additional radial estimates proved for the particular fitted walls. -/
structure SiteWalls (h L : ℝ) (c : Coefficients) (p : Regular L) where
  K : Set ℂ
  W : Set ℂ
  nested : Nested L K W
  core : closedBall 0 h ⊆ interior K
  zeroK : ∀ z ∈ frontier K, total h L (c,p) z = 0
  zeroW : ∀ z ∈ frontier W, total h L (c,p) z = 0
  narrow : K ⊆ closedBall 0 1
  clear : ∀ z ∈ wallGap K W, total h L (c,p) z ≠ 0

/-- Choose a witness once per site if only existence of the local walls is available. -/
def SiteWalls.ofZeroPair {h L : ℝ} {c : Coefficients} {p : Regular L}
    (pair : ZeroPair h L (c,p)) : SiteWalls h L c p :=
  { K := pair.choose
    W := pair.choose_spec.choose
    nested := pair.choose_spec.choose_spec.1
    core := pair.choose_spec.choose_spec.2.1
    zeroK := pair.choose_spec.choose_spec.2.2.1
    zeroW := pair.choose_spec.choose_spec.2.2.2.1
    narrow := pair.choose_spec.choose_spec.2.2.2.2.1
    clear := pair.choose_spec.choose_spec.2.2.2.2.2 }

/-- Sum of the translated outgoing controls and the field scattered by the fixed disks. -/
def installedScatter {q : ℕ} (h : ℝ) (s : Fin q → ℂ) (C : Inputs q) (w : ℂ → ℂ) : ℂ → ℂ :=
  (∑ i, fun x => control h (C i) (x - s i)) + w

/-- Installation data for the actual finite configuration. Chart identities are
needed only outside the closed source core. The configuration may already include
an additional disk and the local wall data may be those of a refit. -/
structure InstallData {q : ℕ} {L h B : ℝ} (a : ℝ) (s : Fin q → ℂ) (S : Configuration B)
    (C : Inputs q) (p : Fin q → Regular L) (w : ℂ → ℂ) where
  positive : 0 < h
  small : h ≤ 1
  inside : ∀ i, ‖s i‖ + L < B
  separated : ∀ i j, i ≠ j → 2*L < dist (s i) (s j)
  walls : ∀ i, SiteWalls h L (C i) (p i)
  emitted : Emitted (disksOf S) w
  chart : ∀ i z, z ∈ closedBall (0:ℂ) L → z ∉ closedBall (0:ℂ) h →
    (incidentPhase a + installedScatter h s C w) (s i + z) = total h L (C i,p i) z
  disk_zero : ∀ d ∈ S.val, ∀ z, dist z d.center = d.radius →
    (incidentPhase a + installedScatter h s C w) z = 0

namespace InstallData

variable {q : ℕ} {L h B a : ℝ} {s : Fin q → ℂ} {S : Configuration B}
  {C : Inputs q} {p : Fin q → Regular L} {w : ℂ → ℂ}

/-- Assemble the data directly from sitewise zero pairs and the disk and chart equations. -/
def ofZeroPairs (hh : 0 < h) (hsmall : h ≤ 1) (inside : ∀ i, ‖s i‖ + L < B)
    (separated : ∀ i j, i ≠ j → 2*L < dist (s i) (s j))
    (pairs : ∀ i, ZeroPair h L (C i,p i)) (emitted : Emitted (disksOf S) w)
    (chart : ∀ i z, z ∈ closedBall (0:ℂ) L → z ∉ closedBall (0:ℂ) h →
      (incidentPhase a + installedScatter h s C w) (s i + z) = total h L (C i,p i) z)
    (disk_zero : ∀ d ∈ S.val, ∀ z, dist z d.center = d.radius →
      (incidentPhase a + installedScatter h s C w) z = 0) : InstallData (h := h) a s S C p w :=
  ⟨hh,hsmall,inside,separated,fun i => SiteWalls.ofZeroPair (pairs i),emitted,chart,disk_zero⟩

variable (d : InstallData (h := h) a s S C p w)

/-- Add a positive-radius disk in the remote fluid, preserving the separation
conditions of the original geometry. -/
def configurationWithDisk {B : ℝ} (S : Configuration B) (b : Disk)
    (pos : 0 < b.radius) (small : b.radius < 1) (remote : 2*B+3 ≤ ‖b.center‖)
    (apart : ∀ e ∈ S.val, 3 ≤ dist b.center e.center) : Configuration B := by
  refine ⟨insert b S.val, ?_, ?_⟩
  · intro e he
    rcases Finset.mem_insert.mp he with rfl | he
    · exact ⟨pos,small,remote⟩
    · exact S.property.1 e he
  · intro e he f hf hne
    rcases Finset.mem_insert.mp he with eb | heOld
    · subst e
      exact apart f ((Finset.mem_insert.mp hf).resolve_left (fun fb => hne fb.symm))
    rcases Finset.mem_insert.mp hf with fb | hfOld
    · subst f
      rw [dist_comm]
      exact apart e heOld
    · exact S.property.2 e heOld f hfOld hne

/-- Refit the same sites with new controls and wall witnesses. The old array
responds anew to the extra disk. Its recomputed scattered field and the new
disk's scattered field together are emitted by the enlarged configuration. -/
def refitWithDisk (b : Disk) (S' : Configuration B) (added : S'.val = insert b S.val)
    (C' : Inputs q) (p' : Fin q → Regular L) (walls' : ∀ i, SiteWalls h L (C' i) (p' i))
    (old fresh : ℂ → ℂ) (ho : Emitted (disksOf S) old)
    (hf : Emitted (closedBall b.center b.radius) fresh)
    (chart : ∀ i z, z ∈ closedBall (0:ℂ) L → z ∉ closedBall (0:ℂ) h →
      (incidentPhase a + installedScatter h s C' (old + fresh)) (s i + z) = total h L (C' i,p' i) z)
    (old_zero : ∀ e ∈ S.val, ∀ z, dist z e.center = e.radius →
      (incidentPhase a + installedScatter h s C' (old + fresh)) z = 0)
    (new_zero : ∀ z, dist z b.center = b.radius →
      (incidentPhase a + installedScatter h s C' (old + fresh)) z = 0) :
    InstallData (h := h) a s S' C' p' (old + fresh) := by
  have sets : disksOf S' = closedBall b.center b.radius ∪ disksOf S := by
    simp only [disksOf, added, Finset.set_biUnion_insert]
  refine ⟨d.positive,d.small,d.inside,d.separated,walls',?_,chart,?_⟩
  · rw [sets]
    exact (ho.restrict subset_union_right).add (hf.restrict subset_union_left)
      ((isCompact_closedBall ..).union (S.val.isCompact_biUnion fun _ _ => isCompact_closedBall ..))
  · intro e he
    rw [added] at he
    rcases Finset.mem_insert.mp he with rfl | he
    · exact new_zero
    · exact old_zero _ he

/-- Closed inner and outer material in physical coordinates. -/
def inner (i : Fin q) := shift (s i) (d.walls i).K
def outer (i : Fin q) := shift (s i) (d.walls i).W

theorem inner_piece (i : Fin q) : Piece (d.inner i) := shift_piece (d.walls i).nested.inner _
theorem outer_piece (i : Fin q) : Piece (d.outer i) := shift_piece (d.walls i).nested.outer _

theorem nested (i : Fin q) : d.inner i ⊆ interior (d.outer i) := by
  let e := (IsometryEquiv.subRight (s i)).toHomeomorph
  change e ⁻¹' (d.walls i).K ⊆ interior (e ⁻¹' (d.walls i).W)
  rw [← e.preimage_interior]
  exact preimage_mono (d.walls i).nested.inside

theorem strict (i : Fin q) : d.inner i ⊂ d.outer i := by
  let e := (IsometryEquiv.subRight (s i)).toHomeomorph
  have ss := (d.walls i).nested.strict
  exact ⟨preimage_mono ss.1, fun rev => ss.2 ((e.surjective.preimage_subset_preimage_iff).mp rev)⟩

/-- The full closed source core is strictly inside the physical inner wall. -/
theorem core (i : Fin q) : closedBall (s i) h ⊆ interior (d.inner i) := by
  let e := (IsometryEquiv.subRight (s i)).toHomeomorph
  change closedBall (s i) h ⊆ interior (e ⁻¹' (d.walls i).K)
  rw [← e.preimage_interior]
  exact fun _ hx => (d.walls i).core (relative_mem hx)

theorem inner_bound (i : Fin q) : d.inner i ⊆ closedBall (s i) 1 := by
  intro x hx
  rw [mem_closedBall, dist_eq_norm]
  exact mem_closedBall_zero_iff.mp ((d.walls i).narrow hx)

theorem outer_bound (i : Fin q) : d.outer i ⊆ closedBall (s i) L := by
  intro x hx
  rw [mem_closedBall, dist_eq_norm]
  exact mem_closedBall_zero_iff.mp ((d.walls i).nested.bound hx)

theorem outer_inside (i : Fin q) : d.outer i ⊆ closedBall (0:ℂ) B :=
  (d.outer_bound i).trans (closedBall_subset_closedBall' (by
    simpa only [dist_zero_right, add_comm L] using (d.inside i).le))

theorem outer_apart : Pairwise fun i j => Disjoint (d.outer i) (d.outer j) :=
  fun i j hij => (closedBall_disjoint_closedBall (by simpa only [two_mul] using d.separated i j hij)).mono
    (d.outer_bound i) (d.outer_bound j)

theorem gap_eq (i : Fin q) : wallGap (d.inner i) (d.outer i) =
    shift (s i) (wallGap (d.walls i).K (d.walls i).W) := by
  let e := (IsometryEquiv.subRight (s i)).toHomeomorph
  change interior (e ⁻¹' (d.walls i).W) \ (e ⁻¹' (d.walls i).K) = _
  rw [← e.preimage_interior]
  rfl

theorem gap_connected (i : Fin q) : IsPreconnected (wallGap (d.inner i) (d.outer i)) := by
  rw [d.gap_eq]
  exact (IsometryEquiv.subRight (s i)).toHomeomorph.isPreconnected_preimage.mpr
    (d.walls i).nested.gap_preconnected

private theorem chart_at (i : Fin q) (x : ℂ) (hx : x - s i ∈ (d.walls i).W)
    (out : x - s i ∉ interior (d.walls i).K) :
    (incidentPhase a + installedScatter h s C w) x = total h L (C i,p i) (x - s i) := by
  simpa only [add_sub_cancel] using
    d.chart i _ ((d.walls i).nested.bound hx) (fun hz => out ((d.walls i).core hz))

theorem wall_zero (i : Fin q) (x : ℂ) (hx : x ∈ frontier (d.inner i) ∨ x ∈ frontier (d.outer i)) :
    (incidentPhase a + installedScatter h s C w) x = 0 := by
  let g := d.walls i
  rcases hx with hx | hx
  · have hk := mem_frontier_shift.mp hx
    exact (d.chart_at i x (g.nested.strict.1 (g.nested.inner.compact.isClosed.frontier_subset hk))
      hk.2).trans (g.zeroK _ hk)
  · have hw := mem_frontier_shift.mp hx
    exact (d.chart_at i x (g.nested.outer.compact.isClosed.frontier_subset hw)
      (fun hk => hw.2 (g.nested.inside (interior_subset hk)))).trans (g.zeroW _ hw)

theorem gap_clear (i : Fin q) (x : ℂ) (hx : x ∈ wallGap (d.inner i) (d.outer i)) :
    (incidentPhase a + installedScatter h s C w) x ≠ 0 := by
  rw [d.gap_eq] at hx
  have localGap : x - s i ∈ wallGap (d.walls i).K (d.walls i).W := hx
  rw [d.chart_at i x (interior_subset localGap.1) (fun hi => localGap.2 (interior_subset hi))]
  exact (d.walls i).clear _ localGap

theorem emitted_total : Emitted ((⋃ i, d.inner i) ∪ disksOf S) (installedScatter h s C w) := by
  let D := (⋃ i, d.inner i) ∪ disksOf S
  have compact : IsCompact D := (isCompact_iUnion fun i => (d.inner_piece i).compact).union
    (S.val.isCompact_biUnion fun _ _ => isCompact_closedBall ..)
  have one (i : Fin q) : Emitted D (fun x => control h (C i) (x - s i)) :=
    (emitted_control_shift d.positive d.small all_series_radiate (C i) (s i)).restrict
      (fun x hx => Or.inl (mem_iUnion.mpr ⟨i, interior_subset (d.core i hx)⟩))
  exact (Emitted.sum (s := Finset.univ) (fun i _ => one i) compact).add
    (d.emitted.restrict subset_union_right) compact

/-- Simultaneous choices of the very same installed walls with the same physical field. -/
theorem unit_family (hq : 0 < q) :
    ∃ (F : ℂ → ℂ) (U : Set (Fin q) ↪o Set ℂ),
      (∀ t, closure (U t) = material S (⋃ i, if i ∈ t then d.outer i else d.inner i)) ∧
      (∀ t, OpenObstacle (U t) ∧ (experiment a F).ClassicalField (closure (U t))
          (incidentPhase a + installedScatter h s C w) ∧
        ∀ x ∈ frontier (closure (U t)), AnalyticWall (closure (U t)) x) ∧
      Wave.Exhausted (experiment a F) U (incidentPhase a + installedScatter h s C w) :=
  many_open_common_geometry hq a S d.inner d.outer d.inner_piece d.outer_piece d.strict
    d.outer_inside d.outer_apart s d.nested d.inner_bound d.gap_connected _ d.emitted_total
    d.wall_zero d.gap_clear d.disk_zero

/-- Absence of bounded chambers for the installed raw field in unit coordinates
gives exactly the selected filled sets after any positive spatial scaling. -/
theorem scaled_exact (hq : 0 < q)
    (empty : Wave.boundedChambers (material S (⋃ i, d.outer i))
      (incidentPhase a + installedScatter h s C w) = ∅) (k : ℝ) (hk : 0 < k) :
    ∃ (F : ℂ → ℂ) (U : Set (Fin q) ↪o Set ℂ),
      (∀ t, closure (U t) = (Scale.dilation k hk) ⁻¹' material S (⋃ i, if i ∈ t then d.outer i else d.inner i)) ∧
      (Scale.wave (experiment a F) k hk).openList = range U ∧
      (Scale.wave (experiment a F) k hk).openList.ncard = 2^q :=
  many_open_scaled_exact_of_no_boundedChambers hq a S d.inner d.outer d.inner_piece
    d.outer_piece d.strict d.outer_inside d.outer_apart s d.nested d.inner_bound d.gap_connected
    _ d.emitted_total d.wall_zero d.gap_clear d.disk_zero empty k hk

/-- The literal unit-frequency experiment has precisely the prescribed material choices. -/
theorem unit_exact (hq : 0 < q)
    (empty : Wave.boundedChambers (material S (⋃ i, d.outer i))
      (incidentPhase a + installedScatter h s C w) = ∅) :
    ∃ (F : ℂ → ℂ) (U : Set (Fin q) ↪o Set ℂ),
      (∀ t, closure (U t) = material S (⋃ i, if i ∈ t then d.outer i else d.inner i)) ∧
      (∀ t, OpenObstacle (U t) ∧ (experiment a F).ClassicalField (closure (U t))
          (incidentPhase a + installedScatter h s C w) ∧
        ∀ x ∈ frontier (closure (U t)), AnalyticWall (closure (U t)) x) ∧
      (experiment a F).openList = range U ∧ (experiment a F).openList.ncard = 2^q := by
  obtain ⟨F,U,mat,members,exhaust⟩ := d.unit_family hq
  have full : closure (U univ) = material S (⋃ i, d.outer i) := by
    simpa only [mem_univ, if_true] using mat univ
  have greatest := (members univ).2.1.greatest_of_no_boundedChambers
    (by simp [Complex.finrank_real_complex]) (members univ).1 (full.symm ▸ empty)
  have list : (experiment a F).openList = range U :=
    Subset.antisymm (fun D hD => exhaust.1 D hD (greatest.2 hD))
      (range_subset_iff.mpr fun t => ⟨(members t).1,_,(members t).2.1⟩)
  refine ⟨F,U,mat,members,list,?_⟩
  rw [list, ← image_univ, ncard_image_of_injective _ U.injective,
    ← powerset_univ, ncard_powerset, ncard_univ, Nat.card_fin]

end InstallData
end OneWave.Many
