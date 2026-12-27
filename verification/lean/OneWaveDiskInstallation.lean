import OneWavePhysicalVariation
import OneWaveSitePassage
import OneWaveCompactExterior
import OneWaveSmallGaps
import OneWaveSharedWall

/-!
# Installing the single-disk refit

The physical solution vanishes on the fixed old disks, the new shrinking
disk, and both of the newly fitted walls at every central site. The upper
and lower bounds on the material of the largest selection are retained.
-/

open Set Metric Filter Topology Schiffer
open scoped Classical
noncomputable section

namespace OneWave.Many
open DiskGeometry Observation Derivative

open private no_boundedChambers_preimage from OneWaveInstallExact

/-- The full open fiber, with its actual inclusion order and common physical field. -/
def ExactCube (q : ℕ) (p : Wave ℂ) : Prop :=
  ∃ (U : Set (Fin q) ↪o Set ℂ) (u : ℂ → ℂ),
    (∀ t, OpenObstacle (U t) ∧ p.ClassicalField (closure (U t)) u ∧
      ∀ x ∈ frontier (closure (U t)), AnalyticWall (closure (U t)) x) ∧
    Wave.Exhausted p U u ∧ Wave.boundedChambers (closure (U univ)) u = ∅ ∧
    p.openList = range U ∧ p.openList.ncard = 2^q ∧
    SmallGaps p.k U ∧ SharedWall U ∧
    ∀ J v, IsCompact J → IsPreconnected Jᶜ → p.Solves J v →
      ∃ t, interior J = U t ∧ v = (closure (U t))ᶜ.indicator u

namespace ArraySetup

variable {q : ℕ} {h L a r₀ r δ : ℝ} {D : ArraySetup q h L a}
  {M : Single} {m : Isolated M} {C : D.Data → Inputs q} {y : ℂ}

/-- The top selection of the recomputed installation. -/
structure Installed (D : ArraySetup q h L a) (y : ℂ) (r₀ r : ℝ) (v : ℂ → ℂ)
    (F : ℂ → ℂ) (T : Set ℂ) : Prop where
  obstacle : OpenObstacle T
  field : (experiment a F).ClassicalField (closure T) v
  lower : ∀ i, closedBall (D.s i) r₀ ⊆ closure T
  upper : closure T ⊆ (windowDomain r D.s D.A.centers)ᶜ ∪ closedBall y 1
  support : closure T ⊆ (D.solids ∪ ⋃ i, closedBall (D.s i) L) ∪ closedBall y 1
  exhaust : Wave.boundedChambers (closure T) v = ∅ → ∀ k : ℝ, ∀ hk : 0 < k,
    ∃ G, ExactCube q (Scale.wave (experiment a G) k hk)

variable (D)

theorem wall_installation {b : Disk} {S : Configuration D.B} (hq : 0 < q) (low : r < 4)
    (added : S.val = insert b D.A.config.val) (small : b.radius < 1)
    {c : Inputs q} {p : LocalInputs q L} {w : ℂ → ℂ}
    (d : InstallData (h:=h) a D.s S c p w)
    (lower : ∀ i, closedBall (0:ℂ) r₀ ⊆ (d.walls i).W)
    (upper : ∀ i, (d.walls i).W ⊆ closedBall (0:ℂ) r) :
    ∃ F T, D.Installed b.center r₀ r (incidentPhase a + installedScatter h D.s c w) F T := by
  obtain ⟨F,U,mat,members,_⟩ := d.unit_family hq
  have full : closure (U univ) = material S (⋃ i, d.outer i) := by
    simpa only [mem_univ, if_true] using mat univ
  have eq : disksOf S = closedBall b.center b.radius ∪ disksOf D.A.config := by
    simp only [disksOf,added,Finset.set_biUnion_insert]
  refine ⟨F,U univ,(members univ).1,(members univ).2.1,?_,?_,?_,?_⟩
  · intro i x hx
    rw [full]
    exact Or.inl (mem_iUnion.mpr ⟨i,lower i (relative_mem hx)⟩)
  · rw [full,material,eq]
    rintro x (hi|hb|hd)
    · obtain ⟨i,hi⟩ := mem_iUnion.mp hi
      have near : ‖x-D.s i‖ ≤ r := mem_closedBall_zero_iff.mp (upper i hi)
      exact Or.inl fun h => ((mem_windowDomain_iff.mp h).1 i).not_ge near
    · exact Or.inr (closedBall_subset_closedBall small.le hb)
    · obtain ⟨e,he,hx⟩ := mem_iUnion₂.mp hd
      have ht := ((mem_closedBall.mp hx).trans (D.A.config.property.1 e he).2.1.le)
      rw [dist_eq_norm] at ht
      exact Or.inl fun h =>
        ((mem_windowDomain_iff.mp h).2 ⟨e.center,D.A.included _ he⟩).not_ge ht
  · rw [full,material,eq]
    rintro x (hi|hb|hd)
    · obtain ⟨i,hi⟩ := mem_iUnion.mp hi
      exact Or.inl (Or.inr (mem_iUnion.mpr ⟨i,d.outer_bound i hi⟩))
    · exact Or.inr (closedBall_subset_closedBall small.le hb)
    · exact Or.inl (Or.inl (Or.inr hd))
  · intro empty k hk
    rw [full] at empty
    obtain ⟨G,V,mat',fields,exhaust,compact⟩ := many_open_common_geometry_scaled hq a S d.inner d.outer
      d.inner_piece d.outer_piece d.strict d.outer_inside d.outer_apart D.s d.nested d.inner_bound
      d.gap_connected _ d.emitted_total d.wall_zero d.gap_clear d.disk_zero k hk
    let u := (incidentPhase a + installedScatter h D.s c w) ∘ Scale.dilation k hk
    have clean : Wave.boundedChambers (closure (V univ)) u = ∅ := by
      rw [mat']
      simpa only [mem_univ,if_true] using
        no_boundedChambers_preimage (Scale.dilation k hk).toHomeomorph _ _ empty
    have top := (fields univ).2.1.greatest_of_no_boundedChambers
      (by simp [Complex.finrank_real_complex]) (fields univ).1 clean
    have list : (Scale.wave (experiment a G) k hk).openList = range V :=
      Subset.antisymm (fun E hE => exhaust.1 E hE (top.2 hE))
        (range_subset_iff.mpr fun t => ⟨(fields t).1,u,(fields t).2.1⟩)
    refine ⟨G,V,u,fields,exhaust,clean,list,?_,?_,?_,?_⟩
    · rw [list,← image_univ,ncard_image_of_injective _ V.injective,
        ← powerset_univ,ncard_powerset,ncard_univ,Nat.card_fin]
    · change SmallGaps (k * 1) V
      rw [mul_one]
      exact d.smallGaps upper low k hk V mat'
    · exact d.sharedWall (b:=b) (by rw [added]; exact Finset.mem_insert_self _ _) k hk V mat'
    intro J v hJ conn sol
    exact compact J v hJ conn sol ((fields univ).2.1.exterior_agreement_compact
      (by simp) (fields univ).1 clean hJ sol)

variable {D}

def RefitAt.totalField (j : D.RefitAt m C y) (t : ℝ) : ℂ → ℂ :=
  D.adjusted M C y t (j.z t) (j.f t)

theorem RefitAt.unfold_total (j : D.RefitAt m C y) (t : ℝ) :
    j.totalField t = incidentPhase a + installedScatter h D.s (C (j.z t))
      (D.A.wave (D.refitted C (j.z t)).2 + M.scatter (shrink y t) (j.f t)) := by
  change _ + ((D.controls _ + _) + _) = _ + (D.controls _ + (_ + _))
  rw [add_assoc]
  rfl

/-- On the selected branch both sets of disk equations and the site
equations are solved by one field. -/
theorem RefitAt.installed (j : D.RefitAt m C y) (hq : 0 < q) (low : r < 4)
    (hy : D.Clearance y)
    (access : ∀ᶠ z in 𝓝 0, ∀ i,
        Nonempty (SitePassage h L r₀ r δ (C z i) (D.localInput (C z) z i))) :
    ∀ᶠ t in 𝓝[>] 0, ∃ F T, D.Installed y r₀ r (j.totalField t) F T := by
  filter_upwards [j.old,j.small.eventually access,self_mem_nhdsWithin] with t old site ht
  let z := j.z t
  let b := shrink y t
  let f := j.f t
  let c := C z
  let p := D.localInput c z
  let g := D.A.wave (D.refitted C z).2
  let fresh := M.scatter b f
  let w (i : Fin q) : SitePassage h L r₀ r δ (c i) (p i) := (site i).some
  obtain ⟨pos,small⟩ := shrink_radius (y:=y) ht
  have apart (d : Disk) (hd : d ∈ D.A.config.val) : 3 ≤ dist b.center d.center := by
    rw [dist_eq_norm]
    exact (hy.reports ⟨d.center,D.A.included _ hd⟩).le
  let S := InstallData.configurationWithDisk D.A.config b pos small hy.remote apart
  have added : S.val = insert b D.A.config.val := rfl
  have diskset : disksOf S = closedBall b.center b.radius ∪ disksOf D.A.config := by
    simp only [disksOf,added,Finset.set_biUnion_insert]
  have emit : Emitted (disksOf S) (g + fresh) := by
    rw [diskset]
    exact ((D.A.scattered _).restrict subset_union_right).add
      ((m.source b pos small f).restrict subset_union_left)
      ((isCompact_closedBall ..).union (D.A.config.val.isCompact_biUnion fun _ _ => isCompact_closedBall ..))
  have data : z = windowEmit m L D.s D.A.centers b f := old
  obtain ⟨win,rep⟩ := windowEmit_readout m (d:=b) pos small hy.central hy.reports f
  rw [←data] at win rep
  have eq (x : ℂ) : (incidentPhase a + installedScatter h D.s c (g + fresh)) x =
      D.field (D.state c z) x + fresh x := by
    change incidentPhase a x + (D.controls c x + (g x + fresh x)) =
      incidentPhase a x + (D.controls c x + g x) + fresh x
    abel
  have chart (i : Fin q) (x : ℂ) (hx : x ∈ closedBall (0:ℂ) L) (_ : x ∉ closedBall (0:ℂ) h) :
      (incidentPhase a + installedScatter h D.s c (g + fresh)) (D.s i+x) =
        total h L (c i,p i) x := by
    have he := win i _ (translated_mem hx)
    rw [add_sub_cancel_left] at he
    rw [eq,show fresh (D.s i+x) = _ from he.symm]
    exact (D.site c z i x hx).symm
  have wall (e : Disk) (he : e ∈ S.val) (x : ℂ) (hx : dist x e.center = e.radius) :
      (incidentPhase a + installedScatter h D.s c (g + fresh)) x = 0 := by
    rw [eq]
    rw [added] at he
    rcases Finset.mem_insert.mp he with hnew | hold
    · subst e
      change D.field (D.refitted C (j.z t)) x + M.scatter b f x = 0
      rw [m.wall b pos small f x hx]
      change _ + -Regular.value (j.f t) (x - y) = 0
      rw [j.fresh t x (mem_closedBall.mpr (hx.trans_le small.le))]
      exact add_neg_cancel _
    · have he := rep ⟨e.center,D.A.included _ hold⟩ x
        (mem_closedBall.mpr (hx.trans_le (D.A.config.property.1 _ hold).2.1.le))
      rw [show fresh x = _ from he.symm]
      exact D.wall c z e hold x hx
  let inst : InstallData (h:=h) a D.s S c p (g + fresh) :=
    ⟨D.hh,D.small,D.inside,D.sep,fun i => (w i).walls,emit,chart,wall⟩
  rw [j.unfold_total]
  exact D.wall_installation hq low added small inst (fun i => (w i).inner) (fun i => (w i).outer)

end ArraySetup
end OneWave.Many
