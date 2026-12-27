import OneWaveCompactList
import OneWavePointRival
import OneWaveExactMeasurement

/-!
# Exact planar lists with no wall smoothness imposed on competitors

A regular closed compact match has to be one of the displayed analytic
solids. If arbitrary compact sets are admitted, there are uncountably many
matches but only the same finitely many interiors. For each interior the
allowed additions are described by the exterior zeros of its field.
-/

open Set Metric OneWave.DiskGeometry
open scoped Classical
noncomputable section

namespace Schiffer

private theorem point_additions {p : Wave ℂ} {D T : Set ℂ} {u : ℂ → ℂ}
    (d : OpenObstacle D) (t : OpenObstacle T) (lt : D ⊂ T)
    (small : p.ClassicalField (closure D) u) (large : p.ClassicalField (closure T) u) :
    ¬ (p.compactList \ p.regularCompactList).Countable := by
  let Z := frontier (closure T) \ closure D
  have inj := (injOn_point_insert (closure D)).mono (show Z ⊆ (closure D)ᶜ from fun _ hx => hx.2)
  have sub : (fun x => insert x (closure D)) '' Z ⊆ p.compactList \ p.regularCompactList := by
    rintro _ ⟨x,hx,rfl⟩
    obtain ⟨compact,conn,_,_,_,_,field⟩ := small.insert_exterior_zero d hx.2 (large.zero x hx.1)
    refine ⟨⟨compact,conn.isPreconnected,u,field⟩,?_⟩
    intro reg
    have closed := reg.2.trans (d.point_insert_core hx.2)
    exact hx.2 (closed ▸ mem_insert x (closure D))
  exact fun h => d.uncountable_wall_outside t lt
    ((mapsTo_image _ _).countable_of_injOn inj (h.mono sub))

/-- The same nonzero pattern realizes an exact Boolean fiber for open C²
obstacles, Dini solids and all regular closed compact obstacles with a
classical solution. Its arbitrary compact matches are classified up to
the choice of extra material on the zero set. -/
theorem problem_one_compact (k : ℝ) (hk : 0 < k) (d : ℂ) (hd : ‖d‖ = 1)
    (q : ℕ) (hq : 0 < q) :
    ∃ (F u : ℂ → ℂ) (U : Set (Fin q) ↪o Set ℂ),
      let p : Wave ℂ := ⟨k,hk,d,hd,F⟩
      (∀ t, OpenObstacle (U t) ∧ p.ClassicalField (closure (U t)) u ∧
        ∀ x ∈ frontier (closure (U t)), AnalyticWall (closure (U t)) x) ∧
      (∃ w, ‖w‖ = 1 ∧ F w ≠ 0) ∧ p.openList = range U ∧ p.openList.ncard = 2^q ∧
      p.measured = closure '' range U ∧ p.regularCompactList = closure '' range U ∧
      p.regularCompactList.Finite ∧ p.regularCompactList.ncard = 2^q ∧
      interior '' p.compactList = range U ∧ ¬ (p.compactList \ p.regularCompactList).Countable ∧
      p.ClassifiesCompact U u ∧
      ∀ J, J ∈ p.compactList ↔ IsCompact J ∧ IsPreconnected Jᶜ ∧
        ∃! t, closure (U t) ⊆ J ∧ ∀ x ∈ J \ closure (U t), u x = 0 := by
  obtain ⟨F,u,U,fields,nz,_,list,count,_,_,_,compact,_⟩ :=
    problem_one_exact_of_angle k hk d hd q (fun θ => OneWave.Many.exact_all_scales q hq θ k hk)
  let p : Wave ℂ := ⟨k,hk,d,hd,F⟩
  have h : p.ClassifiesCompact U u := compact
  have obs (t) := (fields t).1
  have sol (t) := (fields t).2.1
  obtain ⟨reg,meas,fin,card⟩ := h.lists obs sol
  haveI : Nonempty (Fin q) := ⟨⟨0,hq⟩⟩
  have strict : U ∅ ⊂ U univ := U.lt_iff_lt.mpr (empty_ssubset.mpr univ_nonempty)
  exact ⟨F,u,U,fields,nz,list,count,meas,reg,fin,card,h.interiors obs sol,
    point_additions (obs ∅) (obs univ) strict (sol ∅) (sol univ),h,h.compact_iff obs sol⟩

/-- The observation map itself has a nonzero fiber order-isomorphic to
the subsets of q sites. The domain includes every one-sided Dini solid
admitting the specified measurement. -/
theorem Incidence.exact_fibers (a : Incidence ℂ) (q : ℕ) (hq : 0 < q) :
    ∃ f : sphere (0:ℂ) 1 → ℂ, let S := {D : a.domain | a.farField D = f}
      f ≠ 0 ∧ S.Finite ∧ S.ncard = 2^q ∧ Nonempty (Set (Fin q) ≃o S) := by
  obtain ⟨F,_,U,fields,nz,_,_,meas,_⟩ := problem_one_compact a.k a.positive a.d a.unit q hq
  obtain ⟨nonzero,fin,count,iso,_⟩ := a.exact_fiber_of_measured_eq F U (fun t => (fields t).1) nz meas
  exact ⟨(sphere (0:ℂ) 1).restrict F,nonzero,fin,count,iso⟩

end Schiffer
