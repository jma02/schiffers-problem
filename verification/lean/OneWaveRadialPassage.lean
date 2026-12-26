import OneWaveCrossingClear
import Mathlib.Analysis.NormedSpace.Connected
import Mathlib.LinearAlgebra.Complex.FiniteDimensional

/-! # Joining good circles across radial gaps -/

open Set Metric Topology Filter
open scoped Classical
noncomputable section

namespace OneWave.Many

/-- In a two-color closed partition, the first point of the second color and
the last preceding point of the first color delimit an entire gap. -/
private theorem all_left_of_brackets {r L : ℝ} {J A B : Set ℝ}
    (compact : IsCompact J) (range : J ⊆ Icc r L) (start : r ∈ J) (left : r ∈ A)
    (closedA : IsClosed A) (closedB : IsClosed B) (cover : J ⊆ A ∪ B)
    (apart : ∀ x ∈ J, x ∈ A → x ∈ B → False)
    (bridge : ∀ t ∈ Icc r L, t ∉ J → ∃ l ∈ J, ∃ u ∈ J, t ∈ Icc l u ∧
      (J ∩ Icc l u ⊆ A ∨ J ∩ Icc l u ⊆ B)) : J ⊆ A := by
  intro x hx
  by_contra h
  have hxB := (cover hx).resolve_left h
  obtain ⟨b, hb, first⟩ := (compact.inter_right closedB).exists_isMinOn ⟨x,hx,hxB⟩
    (f := id) continuousOn_id
  obtain ⟨a, ha, last⟩ := ((compact.inter_right closedA).inter_right (isClosed_Iic (a := b))).exists_isMaxOn
    ⟨r, ⟨start,left⟩, (range hb.1).1⟩ (f := id) continuousOn_id
  have hab : a < b := lt_of_le_of_ne ha.2 (fun eq ↦ apart b hb.1 (eq ▸ ha.1.2) hb.2)
  have gap {v : ℝ} (hv : v ∈ Ioo a b) : v ∉ J := by
    intro hvJ
    rcases cover hvJ with hvA | hvB
    · exact hv.1.not_ge (last ⟨⟨hvJ,hvA⟩, hv.2.le⟩)
    · exact hv.2.not_ge (first ⟨hvJ,hvB⟩)
  obtain ⟨t, hat, htb⟩ := exists_between hab
  obtain ⟨l, hl, u, hu, ht, side⟩ := bridge t
    ⟨(range ha.1.1).1.trans hat.le, htb.le.trans (range hb.1).2⟩ (gap ⟨hat,htb⟩)
  have hla : l ≤ a := le_of_not_gt fun hal ↦ gap ⟨hal,ht.1.trans_lt htb⟩ hl
  have hbu : b ≤ u := le_of_not_gt fun hub ↦ gap ⟨hat.trans_le ht.2,hub⟩ hu
  rcases side with inA | inB
  · exact apart b hb.1 (inA ⟨hb.1, hla.trans hab.le, hbu⟩) hb.2
  · exact apart a ha.1.1 ha.1.2 (inB ⟨ha.1.1, hla, hab.le.trans hbu⟩)

/-- A preconnected subset contains every good sphere if each missing radius
admits a straight radial passage between good radii on either side. The good
radii can form any compact set. -/
theorem radial_passage {r L : ℝ} {J : Set ℝ} {G : Set ℂ} (hr : 0 < r)
    (compact : IsCompact J) (range : J ⊆ Icc r L) (start : r ∈ J)
    (circles : ∀ t ∈ J, sphere (0:ℂ) t ⊆ G)
    (pass : ∀ t ∈ Icc r L, t ∉ J → ∃ l ∈ J, ∃ u ∈ J, t ∈ Icc l u ∧
      ∃ e : ℂ, ‖e‖ = 1 ∧ ∀ v ∈ Icc l u, v • e ∈ G) :
    ∃ K : Set ℂ, IsPreconnected K ∧ K ⊆ G ∧ ∀ t ∈ J, sphere (0:ℂ) t ⊆ K := by
  let C (t : ℝ) := connectedComponentIn G (t : ℂ)
  let K := ⋃ t ∈ J, C t
  have center {t : ℝ} (ht : t ∈ J) : (t : ℂ) ∈ sphere (0:ℂ) t := by
    simp [Real.norm_of_nonneg (hr.le.trans (range ht).1)]
  have circ {t : ℝ} (ht : t ∈ J) : sphere (0:ℂ) t ⊆ C t :=
    (isPreconnected_sphere (Module.one_lt_rank_of_one_lt_finrank (by simp : 1 < Module.finrank ℝ ℂ))
      (0:ℂ) t).subset_connectedComponentIn (center ht) (circles t ht)
  have sub {t : ℝ} (ht : t ∈ J) : C t ⊆ K := fun _ hx ↦ mem_iUnion₂.mpr ⟨t,ht,hx⟩
  have point {t : ℝ} (ht : t ∈ J) := circ ht (center ht)
  refine ⟨K, ?_, iUnion₂_subset fun _ _ ↦ connectedComponentIn_subset _ _, fun t ht ↦ (circ ht).trans (sub ht)⟩
  apply isPreconnected_iff_subset_of_disjoint_closed.mpr
  intro U V hU hV cover dis
  have eq_empty {S : Set ℂ} (hS : S ⊆ K) : S ∩ (U ∩ V) = ∅ :=
    subset_empty_iff.mp ((inter_subset_inter_left _ hS).trans dis.subset)
  have color {t : ℝ} (ht : t ∈ J) : C t ⊆ U ∨ C t ⊆ V :=
    isPreconnected_iff_subset_of_disjoint_closed.mp isPreconnected_connectedComponentIn
      U V hU hV ((sub ht).trans cover) (eq_empty (sub ht))
  have sep {t : ℝ} (ht : t ∈ J) (hu : (t:ℂ) ∈ U) (hv : (t:ℂ) ∈ V) : False :=
    dis.subset ⟨sub ht (point ht), hu, hv⟩
  have same {l u : ℝ} {e : ℂ} (he : ‖e‖ = 1) (line : ∀ v ∈ Icc l u, v • e ∈ G)
      {a b : ℝ} (ha : a ∈ J) (hb : b ∈ J) (ha' : a ∈ Icc l u) (hb' : b ∈ Icc l u) :
      C a = C b := by
    let f := fun v : ℝ ↦ v • e
    have on {v : ℝ} (hv : v ∈ J) : f v ∈ C v := by
      apply circ hv
      simp [f, he, Real.norm_of_nonneg (hr.le.trans (range hv).1)]
    have lineC := (isPreconnected_Icc.image f (continuous_id.smul continuous_const).continuousOn)
      |>.subset_connectedComponentIn (mem_image_of_mem _ ha') (image_subset_iff.mpr line)
    exact (connectedComponentIn_eq (on ha)).trans
      ((connectedComponentIn_eq (lineC (mem_image_of_mem _ hb'))).trans (connectedComponentIn_eq (on hb)).symm)
  have brackets (t : ℝ) (ht : t ∈ Icc r L) (hn : t ∉ J) :
      ∃ l ∈ J, ∃ u ∈ J, t ∈ Icc l u ∧
        (J ∩ Icc l u ⊆ Complex.ofReal ⁻¹' U ∨ J ∩ Icc l u ⊆ Complex.ofReal ⁻¹' V) := by
    obtain ⟨l, hl, u, hu, ht', e, he, line⟩ := pass t ht hn
    refine ⟨l, hl, u, hu, ht', ?_⟩
    have conn {v : ℝ} (hv : v ∈ J ∩ Icc l u) : (v : ℂ) ∈ C l :=
      same he line hl hv.1 (left_mem_Icc.mpr (ht'.1.trans ht'.2)) hv.2 ▸ point hv.1
    exact (color hl).imp (fun left _ hv ↦ left (conn hv)) (fun right _ hv ↦ right (conn hv))
  have cover' : J ⊆ Complex.ofReal ⁻¹' U ∪ Complex.ofReal ⁻¹' V := fun _ ht ↦ cover (sub ht (point ht))
  rcases cover' start with sr | sr
  · have all := all_left_of_brackets compact range start sr (hU.preimage Complex.continuous_ofReal)
      (hV.preimage Complex.continuous_ofReal) cover' (fun _ ht ↦ sep ht) brackets
    exact Or.inl (iUnion₂_subset fun t ht ↦ (color ht).resolve_right (fun h ↦ sep ht (all ht) (h (point ht))))
  · have all := all_left_of_brackets compact range start sr (hV.preimage Complex.continuous_ofReal)
      (hU.preimage Complex.continuous_ofReal) (fun _ ht ↦ (cover' ht).symm)
      (fun _ ht h₁ h₂ ↦ sep ht h₂ h₁) (by
        intro t ht hn
        obtain ⟨l,hl,u,hu,h,side⟩ := brackets t ht hn
        exact ⟨l,hl,u,hu,h,side.symm⟩)
    exact Or.inr (iUnion₂_subset fun t ht ↦ (color ht).resolve_left (fun h ↦ sep ht (h (point ht)) (all ht)))

/-- Below a single positive threshold, each small-level radius lies in a
bracket whose endpoints are good and whose whole closure lies in one
prescribed zero neighborhood. This gives a single crossing direction for
that entire gap. -/
theorem small_level_brackets {E : Type*} [NormedAddCommGroup E] {Z : ℝ → E} {r L : ℝ}
    (hrL : r ≤ L) (hZ : ContinuousOn Z (Icc r L)) (zr : Z r ≠ 0) (zL : Z L ≠ 0)
    (finite : {t ∈ Icc r L | Z t = 0}.Finite)
    (U : ℝ → Set ℝ) (hU : ∀ z ∈ Icc r L, Z z = 0 → U z ∈ 𝓝 z) :
    ∃ δ > 0, δ ≤ ‖Z r‖ ∧ δ ≤ ‖Z L‖ ∧ ∀ t ∈ Icc r L, ‖Z t‖ < δ →
      ∃ z ∈ Icc r L, Z z = 0 ∧ ∃ l ∈ Icc r L, ∃ u ∈ Icc r L,
        t ∈ Ioo l u ∧ δ ≤ ‖Z l‖ ∧ δ ≤ ‖Z u‖ ∧ Icc l u ⊆ U z := by
  let S := {t ∈ Icc r L | Z t = 0}
  letI : Finite S := finite.to_subtype
  have localBracket (z : S) : ∃ l u : ℝ, z.val ∈ Ioo l u ∧ l ∈ Ioo r L ∧ u ∈ Ioo r L ∧
      Z l ≠ 0 ∧ Z u ≠ 0 ∧ Icc l u ⊆ U z.val := by
    have hin : z.val ∈ Ioo r L := ⟨lt_of_le_of_ne z.2.1.1 (fun h ↦ zr (h ▸ z.2.2)),
      lt_of_le_of_ne z.2.1.2 (fun h ↦ zL (h ▸ z.2.2))⟩
    have isolated : (S \ {z.val})ᶜ ∈ 𝓝 z.val :=
      (show (S \ {z.val}).Finite from finite.diff).isClosed.isOpen_compl.mem_nhds (by simp)
    obtain ⟨η, hη, ball⟩ := Metric.mem_nhds_iff.mp
      (inter_mem (inter_mem (isOpen_Ioo.mem_nhds hin) isolated) (hU _ z.2.1 z.2.2))
    let l := z.val - η/2
    let u := z.val + η/2
    have hl : l < z.val := by dsimp [l]; linarith
    have hu : z.val < u := by dsimp [u]; linarith
    have band : Icc l u ⊆ Metric.ball z.val η := by
      intro t ht
      rw [mem_ball, Real.dist_eq, abs_lt]
      dsimp [l,u] at ht
      constructor <;> linarith [ht.1,ht.2]
    have bl := ball (band (left_mem_Icc.mpr (hl.trans hu).le))
    have bu := ball (band (right_mem_Icc.mpr (hl.trans hu).le))
    exact ⟨l,u,⟨hl,hu⟩,bl.1.1,bu.1.1,
      fun hz ↦ bl.1.2 ⟨⟨Ioo_subset_Icc_self bl.1.1,hz⟩,hl.ne⟩,
      fun hz ↦ bu.1.2 ⟨⟨Ioo_subset_Icc_self bu.1.1,hz⟩,hu.ne'⟩,
      fun _ ht ↦ (ball (band ht)).2⟩
  choose l u inside left right nzl nzu sub using localBracket
  let V := ⋃ z : S, Ioo (l z) (u z)
  let M := ((Icc r L \ V) ∪ Set.range l) ∪ Set.range u
  have compact : IsCompact M := ((isCompact_Icc.diff (isOpen_iUnion fun _ ↦ isOpen_Ioo)).union
    (finite_range l).isCompact).union (finite_range u).isCompact
  have inRange : M ⊆ Icc r L := by
    rintro t ((h | ⟨z, rfl⟩) | ⟨z,rfl⟩)
    · exact h.1
    · exact Ioo_subset_Icc_self (left z)
    · exact Ioo_subset_Icc_self (right z)
  have nonzero : ∀ x ∈ M, Z x ≠ 0 := by
    rintro t ((h | ⟨z,rfl⟩) | ⟨z,rfl⟩)
    · intro zero
      exact h.2 (mem_iUnion.mpr ⟨⟨t,h.1,zero⟩, inside _⟩)
    · exact nzl z
    · exact nzu z
  have hr : r ∈ M := Or.inl (Or.inl ⟨left_mem_Icc.mpr hrL, by
    intro hv
    obtain ⟨z,hz⟩ := mem_iUnion.mp hv
    exact (left z).1.asymm hz.1⟩)
  have hL : L ∈ M := Or.inl (Or.inl ⟨right_mem_Icc.mpr hrL, by
    intro hv
    obtain ⟨z,hz⟩ := mem_iUnion.mp hv
    exact (right z).2.asymm hz.2⟩)
  obtain ⟨m, hm, least⟩ := compact.exists_isMinOn ⟨r,hr⟩ (hZ.norm.mono inRange)
  refine ⟨‖Z m‖, norm_pos_iff.mpr (nonzero m hm), least hr, least hL, ?_⟩
  intro t ht small
  have hv : t ∈ V := by
    by_contra hn
    exact small.not_ge (least (show t ∈ M from Or.inl (Or.inl ⟨ht,hn⟩)))
  obtain ⟨z,hz⟩ := mem_iUnion.mp hv
  exact ⟨z.val,z.2.1,z.2.2,l z,Ioo_subset_Icc_self (left z),u z,Ioo_subset_Icc_self (right z),
    hz,least (Or.inl (Or.inr (mem_range_self z))),least (Or.inr (mem_range_self z)),sub z⟩

/-- Analytic real radial profiles have finite zero sets on the compact
interval when a single endpoint value is nonzero. -/
theorem analytic_small_level_brackets {Z : ℝ → ℝ} {r L : ℝ} (hrL : r ≤ L)
    (hZ : AnalyticOnNhd ℝ Z (Icc r L)) (zr : Z r ≠ 0) (zL : Z L ≠ 0)
    (U : ℝ → Set ℝ) (hU : ∀ z ∈ Icc r L, Z z = 0 → U z ∈ 𝓝 z) :
    ∃ δ > 0, δ ≤ |Z r| ∧ δ ≤ |Z L| ∧ ∀ t ∈ Icc r L, |Z t| < δ →
      ∃ z ∈ Icc r L, Z z = 0 ∧ ∃ l ∈ Icc r L, ∃ u ∈ Icc r L,
        t ∈ Ioo l u ∧ δ ≤ |Z l| ∧ δ ≤ |Z u| ∧ Icc l u ⊆ U z := by
  have h := CrossingClear.finite_zeros isCompact_Icc isPreconnected_Icc
    (Complex.ofRealCLM.comp_analyticOnNhd hZ) (left_mem_Icc.mpr hrL) (Complex.ofReal_ne_zero.mpr zr)
  exact small_level_brackets hrL hZ.continuousOn zr zL (by simpa [Function.comp_def] using h) U hU

/-- At every sufficiently small level one radial direction per original zero
neighborhood suffices to connect all good circles, including the two boundary
circles. The threshold is chosen before the set and passage directions. -/
theorem analytic_radial_passage {Z : ℝ → ℝ} {r L : ℝ} (hr : 0 < r) (hrL : r ≤ L)
    (hZ : AnalyticOnNhd ℝ Z (Icc r L)) (zr : Z r ≠ 0) (zL : Z L ≠ 0)
    (U : ℝ → Set ℝ) (hU : ∀ z ∈ Icc r L, Z z = 0 → U z ∈ 𝓝 z) :
    ∃ δ > 0, ∀ ε ∈ Ioc 0 δ, ε ≤ |Z r| ∧ ε ≤ |Z L| ∧ ∀ G : Set ℂ,
      (∀ t ∈ Icc r L, ε ≤ |Z t| → sphere (0:ℂ) t ⊆ G) →
      (∀ z ∈ Icc r L, Z z = 0 → ∃ e : ℂ, ‖e‖ = 1 ∧ ∀ v ∈ Icc r L ∩ U z, v • e ∈ G) →
      ∃ K : Set ℂ, IsPreconnected K ∧ K ⊆ G ∧ ∀ t ∈ Icc r L, ε ≤ |Z t| → sphere (0:ℂ) t ⊆ K := by
  obtain ⟨δ,hδ,left,right,bracket⟩ := analytic_small_level_brackets hrL hZ zr zL U hU
  refine ⟨δ,hδ,fun ε he ↦ ⟨he.2.trans left,he.2.trans right,?_⟩⟩
  intro G circles passage
  let J := {t ∈ Icc r L | ε ≤ |Z t|}
  have incl : J ⊆ Icc r L := fun _ ht ↦ ht.1
  have comp : IsCompact J := isCompact_Icc.of_isClosed_subset
    (isClosed_Icc.isClosed_le continuousOn_const hZ.continuousOn.abs) incl
  apply (radial_passage hr comp incl ⟨left_mem_Icc.mpr hrL,he.2.trans left⟩
    (fun t ht ↦ circles t ht.1 ht.2) ?_).imp
  · rintro K ⟨pre,sub,all⟩
    exact ⟨pre,sub,fun t ht good ↦ all t ⟨ht,good⟩⟩
  intro t ht bad
  have small : |Z t| < ε := lt_of_not_ge (fun h ↦ bad ⟨ht,h⟩)
  obtain ⟨z,hz,zero,l,hl,u,hu,hit,gl,gu,within⟩ := bracket t ht (small.trans_le he.2)
  obtain ⟨e,unit,line⟩ := passage z hz zero
  exact ⟨l,⟨hl,he.2.trans gl⟩,u,⟨hu,he.2.trans gu⟩,Ioo_subset_Icc_self hit,
    e,unit,fun v hv ↦ line v ⟨⟨hl.1.trans hv.1,hv.2.trans hu.2⟩,within hv⟩⟩

end OneWave.Many
