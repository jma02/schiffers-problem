import FiniteCrossingSectors

/-!
# Sections of a differentiable crossing chart

A horizontal direction separating the finitely many differentials gives two
opposite half-sections. The nonempty final and initial segments of the
projected slopes yield exactly twice the number of walls minus one distinct
material patterns. All patterns are realized by open sets in the ambient
space, so the comparison applies to the actual field.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList

variable {E X ι : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
  [NormedAddCommGroup X] [NormedSpace ℝ X] [Fintype ι]

/-- A common one-sided graph chart centered at the crossing. Regularity of
the graphs is local. The distinct differentials are the geometric contact
input. -/
structure CrossingChart (E : Type*) [NormedAddCommGroup E] [NormedSpace ℝ E]
    (q : X) (wall : ι → Set X) where
  coord : E × ℝ ≃ₜ X
  center : coord (0,0) = q
  height : ι → E → ℝ
  zero : ∀ i, height i 0 = 0
  continuousNear : ∀ i, ∀ᶠ y in 𝓝 (0 : E), ContinuousAt (height i) y
  slope : ι → E →L[ℝ] ℝ
  derivative : ∀ i, HasFDerivAt (height i) (slope i) 0
  distinct : Function.Injective slope
  material : ∀ i, ∀ᶠ z : E × ℝ in 𝓝 (0,0), coord z ∈ wall i ↔ z.2 ≤ height i z.1

/-- Avoid the finitely many hyperplanes on which two wall slopes agree. -/
theorem exists_crossing_direction (L : ι → E →L[ℝ] ℝ) (inj : Function.Injective L) :
    ∃ v : E, Function.Injective (fun i => L i v) := by
  let I := {p : ι × ι // p.1 ≠ p.2}
  let good := fun p : I => {v : E | L p.val.1 v ≠ L p.val.2 v}
  have dense (p : I) : Dense (good p) := by
    apply dense_iff_inter_open.mpr
    intro U ho hu
    by_contra hempty
    obtain ⟨x,hx⟩ := hu
    have eq : (L p.val.1 : E → ℝ) =ᶠ[𝓝 x] L p.val.2 :=
      (show ∀ᶠ y in 𝓝 x, y ∈ U from ho.mem_nhds hx).mono fun y hy => by_contra fun hn => hempty ⟨y,hy,hn⟩
    exact p.property (inj (((L p.val.1).hasFDerivAt.congr_of_eventuallyEq eq.symm).unique
      (L p.val.2).hasFDerivAt))
  have many (s : Finset I) : Dense {v : E | ∀ p ∈ s, v ∈ good p} := by
    induction s using Finset.induction_on with
    | empty => simp
    | insert p s _ ih =>
      have h := ih.inter_of_isOpen_right (dense p) (isOpen_ne_fun (L _).continuous (L _).continuous)
      simpa only [Finset.forall_mem_insert,Set.setOf_and,Set.inter_comm] using h
  obtain ⟨v,hv⟩ := (many Finset.univ).nonempty
  exact ⟨v,fun i j h => by_contra fun hn => hv ⟨(i,j),hn⟩ (Finset.mem_univ _) h⟩

namespace CrossingChart

variable {q : X} {wall : ι → Set X} (c : CrossingChart E q wall)

omit [NormedSpace ℝ X] in
/-- The ray slightly below the projected slope of j realizes precisely the
walls at or above that slope. Reversing v realizes the initial segments. -/
theorem upper_pattern (v : E) (j : ι) :
    CrossingPattern q wall {i | c.slope j v ≤ c.slope i v} := by
  let a := fun i => c.slope i v
  have gap : ∀ᶠ d in 𝓝[<] (a j), ∀ i, a i < a j → a i < d := by
    apply Filter.eventually_all.mpr
    intro i
    by_cases h : a i < a j
    · exact ((lt_mem_nhds h).filter_mono nhdsWithin_le_nhds).mono fun _ hd _ => hd
    · exact Filter.Eventually.of_forall fun _ hi => (h hi).elim
  obtain ⟨d,hd,sep⟩ := ((show ∀ᶠ d in 𝓝[<] (a j), d < a j from self_mem_nhdsWithin).and gap).exists
  let ray := fun t : ℝ => (t • v, t * d)
  have lim : Tendsto ray (𝓝[>] 0) (𝓝 (0,0)) := by
    have hcont : Continuous ray := (continuous_id.smul continuous_const).prodMk
      (continuous_id.mul continuous_const)
    simpa [ray] using (hcont.continuousAt (x := 0)).tendsto.mono_left (nhdsWithin_le_nhds (s := Ioi 0))
  have strictSide : ∀ᶠ t in 𝓝[>] 0, ∀ i,
      (a j ≤ a i → (ray t).2 < c.height i (ray t).1) ∧
      (a i < a j → c.height i (ray t).1 < (ray t).2) := by
    apply Filter.eventually_all.mpr
    intro i
    have diff : HasDerivAt (fun t : ℝ => c.height i (t • v)) (a i) 0 := by
      simpa [HasLineDerivAt,a] using (c.derivative i).hasLineDerivAt v
    have slopeLimit : Tendsto (fun t : ℝ => c.height i (t • v) / t) (𝓝[>] 0) (𝓝 (a i)) := by
      simpa [div_eq_inv_mul, c.zero] using diff.tendsto_slope_zero_right
    rcases le_or_gt (a j) (a i) with h | h
    · filter_upwards [slopeLimit.eventually_const_lt (hd.trans_le h), self_mem_nhdsWithin] with t ht htpos
      exact ⟨fun _ => by simpa [ray,mul_comm] using (lt_div_iff₀ htpos).mp ht,
        fun h' => (h.not_gt h').elim⟩
    · filter_upwards [slopeLimit.eventually_lt_const (sep i h), self_mem_nhdsWithin] with t ht htpos
      exact ⟨fun h' => (h.not_ge h').elim,
        fun _ => by simpa [ray,mul_comm] using (div_lt_iff₀ htpos).mp ht⟩
  have charts : ∀ᶠ z : E × ℝ in 𝓝 (0,0), ∀ i,
      (∀ᶠ z' in 𝓝 z, c.coord z' ∈ wall i ↔ z'.2 ≤ c.height i z'.1) ∧
      ContinuousAt (c.height i) z.1 := by
    apply Filter.eventually_all.mpr
    intro i
    exact (eventually_eventually_nhds.mpr (c.material i)).and
      ((continuous_fst.continuousAt (x := ((0 : E), (0 : ℝ)))).tendsto.eventually (c.continuousNear i))
  apply mem_closure_of_tendsto (c.center ▸ c.coord.continuous.continuousAt.tendsto.comp lim)
  filter_upwards [lim.eventually charts,strictSide] with t hchart hsign
  rw [mem_interior_iff_mem_nhds, Function.comp_apply, ← c.coord.map_nhds_eq]
  change ∀ᶠ z in 𝓝 (ray t), ∀ i, c.coord z ∈ wall i ↔ a j ≤ a i
  apply Filter.eventually_all.mpr
  intro i
  have hcont := (hchart i).2.comp (continuous_fst.continuousAt (x := ray t))
  rcases le_or_gt (a j) (a i) with h | h
  · filter_upwards [(hchart i).1,
      continuous_snd.continuousAt.tendsto.eventually_lt hcont.tendsto ((hsign i).1 h)] with z hz hlt
    exact ⟨fun _ => h,fun _ => hz.mpr hlt.le⟩
  · filter_upwards [(hchart i).1,
      hcont.tendsto.eventually_lt continuous_snd.continuousAt.tendsto ((hsign i).2 h)] with z hz hlt
    exact ⟨fun h' => (hlt.not_ge (hz.mp h')).elim,fun h' => (h.not_ge h').elim⟩

include c

omit [NormedSpace ℝ X] in
/-- The two chains of nonempty slope segments overlap exactly in the
all-material pattern. The all-fluid sector is absent from this count. -/
theorem patterns [Nonempty ι] :
    ∃ P : Finset (Set ι), P.card + 1 = 2 * Fintype.card ι ∧
      (∀ p ∈ P, p.Nonempty) ∧ ∀ p ∈ P, CrossingPattern q wall p := by
  obtain ⟨v,hinj⟩ := exists_crossing_direction c.slope c.distinct
  let a := fun i => c.slope i v
  let up := fun j => {i | a j ≤ a i}
  let down := fun j => {i | a i ≤ a j}
  have iu : Function.Injective up := by
    intro j k he
    have hj : j ∈ up k := he ▸ (show j ∈ up j from le_refl (a j))
    have hk : k ∈ up j := he ▸ (show k ∈ up k from le_refl (a k))
    exact hinj (le_antisymm hk hj)
  have idn : Function.Injective down := by
    intro j k he
    have hj : j ∈ down k := he ▸ (show j ∈ down j from le_refl (a j))
    have hk : k ∈ down j := he ▸ (show k ∈ down k from le_refl (a k))
    exact hinj (le_antisymm hj hk)
  let U := Finset.univ.image up
  let D := Finset.univ.image down
  have hmax : (univ : Set ι) ∈ D := by
    obtain ⟨j,hj,max⟩ := Finset.univ.exists_max_image a Finset.univ_nonempty
    exact Finset.mem_image.mpr ⟨j,hj,eq_univ_of_forall fun i => max i (Finset.mem_univ _)⟩
  have dis : Disjoint U (D.erase univ) := by
    apply Finset.disjoint_left.mpr
    intro p hp hp'
    obtain ⟨j,_,hj⟩ := Finset.mem_image.mp hp
    obtain ⟨k,_,hk⟩ := Finset.mem_image.mp (Finset.mem_erase.mp hp').2
    have hjp : j ∈ p := hj ▸ (show j ∈ up j from le_refl (a j))
    have hjk : j ∈ down k := hk ▸ hjp
    apply (Finset.mem_erase.mp hp').1
    apply eq_univ_of_forall
    intro i
    rcases le_total (a i) (a k) with hi | hi
    · exact hk ▸ (show i ∈ down k from hi)
    · exact hj ▸ (show i ∈ up j from hjk.trans hi)
  let P := U ∪ D.erase univ
  have card : P.card + 1 = 2 * Fintype.card ι := by
    have ucard : U.card = Fintype.card ι := by simp [U,Finset.card_image_of_injective _ iu]
    have dcard : D.card = Fintype.card ι := by simp [D,Finset.card_image_of_injective _ idn]
    have := Finset.card_erase_add_one hmax
    dsimp only [P]
    rw [Finset.card_union_of_disjoint dis,ucard]
    omega
  have alternatives (p : Set ι) (hp : p ∈ P) :
      (∃ i, up i = p) ∨ ∃ i, down i = p := by
    rcases Finset.mem_union.mp hp with h | h
    · obtain ⟨i,_,hi⟩ := Finset.mem_image.mp h
      exact Or.inl ⟨i,hi⟩
    · obtain ⟨i,_,hi⟩ := Finset.mem_image.mp (Finset.mem_erase.mp h).2
      exact Or.inr ⟨i,hi⟩
  refine ⟨P,card,?_,?_⟩
  · intro p hp
    rcases alternatives p hp with ⟨j,rfl⟩ | ⟨j,rfl⟩ <;> exact ⟨j,le_refl (a j)⟩
  · intro p hp
    rcases alternatives p hp with ⟨j,rfl⟩ | ⟨j,rfl⟩
    · exact c.upper_pattern v j
    · simpa [down,a] using c.upper_pattern (-v) j

/-- The charged chambers themselves, with compact closures and their exact
location between the two filled enclosures. -/
theorem free_chambers [Nonempty ι] {r : Data X} {S : Finset (Set X)} {M : Set X}
    (hr : Regular r) (hk : IsCompact r.region) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (hq : q ∈ frontier (sea r.anchor S)) (ownersAt : ∀ i, wall i ∈ owners S q)
    (hm : M ∈ r.fiber) (hfree : sea r.anchor (free S q) ⊆ Mᶜ) :
    ∃ C : Finset (Set X), C.card + 1 = 2 * Fintype.card ι ∧ ∀ B ∈ C,
      B ∈ chambers (r.field M) ∧ B ⊆ interior (sea r.anchor S)ᶜ ∩ sea r.anchor (free S q) := by
  obtain ⟨P,hcard,hn,hp⟩ := c.patterns
  obtain ⟨C,hcount,hC⟩ := crossing_pattern_chambers hr valid hq ownersAt hm hfree P hn hp
  refine ⟨C,hcount ▸ hcard,?_⟩
  intro B hb
  obtain ⟨hB,loc⟩ := hC B hb
  have sub : B ⊆ r.region := fun _ hx => by_contra fun h =>
    (interior_subset (loc hx).1) (Data.far_sea valid h)
  exact ⟨⟨hB,hk.of_isClosed_subset isClosed_closure (closure_minimal sub r.closed)⟩,loc⟩

/-- All matching solids inside the filled free enclosure pay the crossing
charge. For two transverse walls this gives three chambers. -/
theorem free_budget [Nonempty ι] {r : Data X} {S : Finset (Set X)} {M : Set X}
    (hr : Regular r) (hk : IsCompact r.region) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (hq : q ∈ frontier (sea r.anchor S)) (ownersAt : ∀ i, wall i ∈ owners S q)
    (hm : M ∈ r.fiber) (hfin : (chambers (r.field M)).Finite)
    (hfree : sea r.anchor (free S q) ⊆ Mᶜ) :
    {B ∈ chambers (r.field M) | B ⊆ (sea r.anchor (free S q))ᶜ}.ncard + 2 * Fintype.card ι ≤
      {B ∈ chambers (r.field M) | B ⊆ (sea r.anchor S)ᶜ}.ncard + 1 := by
  obtain ⟨P,hcard,hn,hp⟩ := c.patterns
  have h := crossing_pattern_budget hr hk valid hq ownersAt hm hfin hfree P hn hp
  omega

end CrossingChart
end Schiffer.FiniteList

namespace Schiffer.Wave
open FiniteList

variable {X V ι : Type*} [NormedAddCommGroup X] [InnerProductSpace ℝ X]
  [FiniteDimensional ℝ X] [NormedAddCommGroup V] [NormedSpace ℝ V] [Fintype ι] [Nonempty ι]

/-- For a single physical measurement one compact set works for all finite
subfamilies, crossing points, witnesses and choices of their exterior fields.
Every anchor outside that compact set selects the same comparison seas. -/
theorem classical_crossing_free_budget (p : Wave X) (hn : 2 ≤ Module.finrank ℝ X)
    (ha : p.classicalList.Nonempty) :
    ∃ K : Set X, IsCompact K ∧ ∀ a ∉ K, ∀ (S : Finset (Set X)),
      (∀ D ∈ S, D ∈ p.classicalList) → ∀ q ∈ frontier (sea a S), ∀ wall : ι → Set X,
      (∀ i, wall i ∈ owners S q) → CrossingChart V q wall →
      ∀ M ∈ p.classicalList, sea a (free S q) ⊆ Mᶜ → ∀ u, p.ClassicalField M u →
      {B ∈ boundedChambers M u | B ⊆ (sea a (free S q))ᶜ}.ncard + 2 * Fintype.card ι ≤
        {B ∈ boundedChambers M u | B ⊆ (sea a S)ᶜ}.ncard + 1 := by
  obtain ⟨r,eq,hr,hk,_,_,finite,fields⟩ := p.classical_comparison_data hn ha
  refine ⟨r.region,hk,?_⟩
  intro a haK S valid q hq wall ho chart M hm hfree u hu
  have valid' : ∀ D ∈ S, D ∈ r.fiber := fun D hd => eq ▸ valid D hd
  have hm' : M ∈ r.fiber := eq ▸ hm
  have same {T : Finset (Set X)} (ht : ∀ D ∈ T, D ∈ r.fiber) : sea r.anchor T = sea a T :=
    connectedComponentIn_eq (Data.far_sea ht haK)
  have parent := same valid'
  have child := same (T := free S q) (fun D hd => valid' D (mem_free.mp hd).1)
  obtain ⟨field,agree⟩ := fields M hm'
  rw [hu.boundedChambers_congr field hn hm,agree,← parent,← child]
  exact chart.free_budget hr hk valid' (parent ▸ hq) ho hm' (finite M hm') (child ▸ hfree)

end Schiffer.Wave
