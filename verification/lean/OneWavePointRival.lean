import ProblemOneExact
import OneWaveNodalRival

/-! # Adding isolated exterior zeros to a compact obstacle

For strictly nested open obstacles, the part of the larger wall outside the smaller
closed material is uncountable. Adding any one of these points preserves the smaller
material's interior and the connectedness of its exterior.
-/

open Set Metric Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer

open private Schiffer.Wave.ball_sdiff_countable from OneWaveExteriorTest

/-- Countably many deletions cannot disconnect an open planar region. -/
theorem connected_open_sdiff_countable {O Z : Set ℂ} (op : IsOpen O) (conn : IsConnected O)
    (count : Z.Countable) : IsConnected (O \ Z) := by
  obtain ⟨x,hx⟩ := conn.nonempty
  obtain ⟨a,ha,hz⟩ := mem_closure_iff.mp (count.dense_compl ℝ x) O op hx
  have ha' : a ∈ O \ Z := ⟨ha,hz⟩
  let C := connectedComponentIn (O \ Z) a
  have haC : a ∈ C := mem_connectedComponentIn ha'
  have loc {x : ℂ} (hx : x ∈ O) (hc : x ∈ closure C) :
      ∃ r > 0, ball x r \ Z ⊆ C := by
    obtain ⟨r,hr,sub⟩ := Metric.mem_nhds_iff.mp (op.mem_nhds hx)
    obtain ⟨y,hy,hyC⟩ := mem_closure_iff.mp hc (ball x r) isOpen_ball (mem_ball_self hr)
    have out := (connectedComponentIn_subset (O \ Z) a hyC).2
    refine ⟨r,hr,?_⟩
    change _ ⊆ connectedComponentIn (O \ Z) a
    rw [connectedComponentIn_eq hyC]
    exact (Schiffer.Wave.ball_sdiff_countable (by simp) count x hr).subset_connectedComponentIn
      (show y ∈ ball x r \ Z from ⟨hy,out⟩) (fun z h => ⟨sub h.1,h.2⟩)
  have neighborhood {x : ℂ} (hx : x ∈ O) (hc : x ∈ closure C) : x ∈ interior (closure C) := by
    obtain ⟨r,hr,sub⟩ := loc hx hc
    apply isOpen_ball.subset_interior_iff.mpr _ (mem_ball_self hr)
    exact fun z h => closure_mono sub (isOpen_ball.inter_closure ⟨h,count.dense_compl ℝ z⟩)
  have all := conn.isPreconnected.subset_of_closure_inter_subset isOpen_interior
    ⟨a,ha,neighborhood ha (subset_closure haC)⟩ (fun x hx => neighborhood hx.2
      (closure_minimal interior_subset isClosed_closure hx.1))
  have eq : O \ Z = C := by
    refine subset_antisymm ?_ (connectedComponentIn_subset _ _)
    intro x hx
    obtain ⟨r,hr,sub⟩ := loc hx.1 (interior_subset (all hx.1))
    exact sub ⟨mem_ball_self hr,hx.2⟩
  exact ⟨⟨a,ha'⟩,eq ▸ isPreconnected_connectedComponentIn⟩

/-- The larger wall separates two open portions of the smaller exterior. -/
theorem OpenObstacle.uncountable_wall_outside {D T : Set ℂ} (d : OpenObstacle D)
    (t : OpenObstacle T) (lt : D ⊂ T) : ¬ (frontier (closure T) \ closure D).Countable := by
  intro count
  let Z := frontier (closure T) \ closure D
  let O := (closure D)ᶜ \ Z
  have conn : IsConnected O := connected_open_sdiff_countable isClosed_closure.isOpen_compl d.exterior count
  obtain ⟨x,hxT,hxD⟩ : (T \ closure D).Nonempty := diff_nonempty.mpr
    (fun h => lt.2 (d.regular ▸ t.isOpen.subset_interior_iff.mpr h))
  obtain ⟨y,hy⟩ := nonempty_compl.mpr t.solid.compact.ne_univ
  have hyO : y ∈ O := ⟨fun h => hy (closure_mono lt.1 h),
    fun h => hy (isClosed_closure.frontier_subset h.1)⟩
  have hxO : x ∈ O := ⟨hxD,fun h => h.1.2 (t.regular.symm ▸ hxT)⟩
  have out : O ⊆ (closure T)ᶜ := FiniteList.no_cross conn.isPreconnected
    isClosed_closure.isOpen_compl ⟨y,hyO,hy⟩ (by
      intro z wall hz
      rw [frontier_compl] at wall
      exact hz.2 ⟨wall,hz.1⟩)
  exact out hxO (subset_closure hxT)

/-- The extra point contributes no material to the regular closed part. -/
theorem OpenObstacle.point_insert_core {D : Set ℂ} (d : OpenObstacle D) {x : ℂ}
    (hx : x ∉ closure D) : closure (interior (insert x (closure D))) = closure D := by
  have apart : Disjoint (closure ({x}:Set ℂ)) (closure (closure D)) := by simpa using hx
  rw [←singleton_union,interior_union_of_disjoint_closure apart,interior_singleton,empty_union,d.regular]

/-- Different points outside fixed material give different enlarged compact sets. -/
theorem injOn_point_insert (K : Set ℂ) : InjOn (fun x => insert x K) Kᶜ := by
  intro x hx y _ he
  change insert x K = insert y K at he
  have mem : x ∈ insert y K := by rw [←he]; exact mem_insert x K
  exact mem.resolve_right hx

/-- Inserting one exterior zero of the physical field yields compact material
with connected complement and the same scattering data. Its isolated material
point violates regular closedness. -/
theorem Wave.ClassicalField.insert_exterior_zero {p : Wave ℂ} {D : Set ℂ} {u : ℂ → ℂ}
    (d : OpenObstacle D) (hu : p.ClassicalField (closure D) u) {x : ℂ}
    (hx : x ∉ closure D) (zero : u x = 0) :
    let J := insert x (closure D)
    let v := (closure D)ᶜ.indicator u
    IsCompact J ∧ IsConnected Jᶜ ∧ interior J = D ∧ ¬ Solid J ∧
      p.Solves J v ∧ p.FarExpansion v ∧ p.ClassicalField J u := by
  dsimp only
  have dim : 2 ≤ Module.finrank ℝ ℂ := by rw [Complex.finrank_real_complex]
  have sub : closure D ⊆ insert x (closure D) := subset_insert _ _
  have compact := d.solid.compact.insert x
  have vanish : ∀ y ∈ insert x (closure D), (closure D)ᶜ.indicator u y = 0 := by
    rintro y (rfl | hy)
    · simpa only [indicator_of_mem (show y ∈ (closure D)ᶜ from hx)] using zero
    · exact indicator_of_notMem (notMem_compl_iff.mpr hy) u
  have ext := hu.extend dim d.solid.compact
  refine ⟨compact,?_,hu.interior_nodal_enlargement dim d sub vanish,?_,
    ext.1.nodal_enlargement sub vanish,ext.2,(hu.nodal_enlargement dim d compact sub vanish).2⟩
  · have conn := connected_open_sdiff_countable isClosed_closure.isOpen_compl d.exterior
      (countable_singleton x)
    simpa only [← singleton_union,compl_union,diff_eq,inter_comm] using conn
  · intro solid
    have h := solid.regular (mem_insert x (closure D))
    rw [d.point_insert_core hx] at h
    exact hx h

/-- The exact open fiber and the point additions use the very same experiment.
For every strict inclusion of masks, uncountably many points of the larger
wall can be appended individually to the smaller material. -/
theorem problem_one_exact_point_rivals (k : ℝ) (hk : 0 < k) (d : ℂ) (hd : ‖d‖ = 1)
    (q : ℕ) (hq : 0 < q) :
    ∃ (F u : ℂ → ℂ) (U : Set (Fin q) ↪o Set ℂ),
      let p : Wave ℂ := ⟨k,hk,d,hd,F⟩
      (∃ w, ‖w‖ = 1 ∧ F w ≠ 0) ∧ p.openList = range U ∧ p.openList.ncard = 2^q ∧
      (∀ t, OpenObstacle (U t) ∧ p.ClassicalField (closure (U t)) u) ∧
      ∀ s t, s ⊂ t →
        let Z := frontier (closure (U t)) \ closure (U s)
        let v := (closure (U s))ᶜ.indicator u
        ¬ Z.Countable ∧ ¬ ((fun x => insert x (closure (U s))) '' Z).Countable ∧
          ∀ x ∈ Z, let J := insert x (closure (U s))
            u x = 0 ∧ IsCompact J ∧ IsConnected Jᶜ ∧ interior J = U s ∧ ¬ Solid J ∧
              p.Solves J v ∧ p.FarExpansion v ∧ p.ClassicalField J u := by
  obtain ⟨F,u,U,fields,nz,_,list,card,_⟩ := problem_one_exact k hk d hd q hq
  refine ⟨F,u,U,nz,list,card,fun t => ⟨(fields t).1,(fields t).2.1⟩,?_⟩
  intro s t lt
  let Z := frontier (closure (U t)) \ closure (U s)
  have many := (fields s).1.uncountable_wall_outside (fields t).1 (U.lt_iff_lt.mpr lt)
  have inj := (injOn_point_insert (closure (U s))).mono (show Z ⊆ (closure (U s))ᶜ from
    fun _ hx => hx.2)
  refine ⟨many,fun count => many ((mapsTo_image _ _).countable_of_injOn inj count),?_⟩
  intro x hx
  have zero := (fields t).2.1.zero x hx.1
  exact ⟨zero,(fields s).2.1.insert_exterior_zero (fields s).1 hx.2 zero⟩

/-- In the same experiment as a Boolean open fiber, one fixed continuous total
field supplies uncountably many compact nonregular rivals with connected exterior,
the full inverse-radius expansion, and the same nonempty material interior. -/
theorem problem_one_uncountably_many_compact_rivals (a : Incidence ℂ) (q : ℕ) (hq : 0 < q) :
    ∃ (F v : ℂ → ℂ) (D : Set ℂ), OpenObstacle D ∧
      (∃ w, ‖w‖ = 1 ∧ F w ≠ 0) ∧ (a.record F).openList.ncard = 2^q ∧
      (a.record F).Solves (closure D) v ∧ (a.record F).FarExpansion v ∧
      ¬ {J : Set ℂ | IsCompact J ∧ IsConnected Jᶜ ∧ interior J = D ∧
        ¬ Solid J ∧ (a.record F).Solves J v}.Countable := by
  obtain ⟨F,u,U,nz,_,card,fields,point⟩ := problem_one_exact_point_rivals
    a.k a.positive a.d a.unit q hq
  letI : Nonempty (Fin q) := ⟨⟨0,hq⟩⟩
  let D := U ∅
  let v := (closure D)ᶜ.indicator u
  have ext : (a.record F).Solves (closure D) v ∧ (a.record F).FarExpansion v :=
    (fields ∅).2.extend (by simp) (fields ∅).1.solid.compact
  obtain ⟨_,many,each⟩ := point ∅ univ (empty_ssubset.mpr univ_nonempty)
  refine ⟨F,v,D,(fields ∅).1,nz,card,ext.1,ext.2,fun count => many (count.mono ?_)⟩
  rintro J ⟨x,hx,rfl⟩
  obtain ⟨_,compact,conn,core,irreg,solve,_,_⟩ := each x hx
  exact ⟨compact,conn,core,irreg,solve⟩

end Schiffer
