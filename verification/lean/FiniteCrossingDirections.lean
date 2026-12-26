import FiniteCrossingCharts

/-!
# Strict sign patterns in a generic two-plane

No hemisphere condition is imposed on the oriented normals. Projectively
distinct real linear forms restrict to distinct lines on one plane. Its
opposite rays give complementary sign patterns, with half of the patterns
on each prescribed side.
-/

open Set
open scoped Classical
noncomputable section
namespace Schiffer.FiniteList
open Filter Topology

variable {V ι : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V] [Fintype ι] [Nonempty ι]

/-- Count strict material sign patterns for the original oriented
functionals. Their realizers lie in the span of two fixed vectors. -/
theorem two_plane_sign_patterns (L : ι → V →L[ℝ] ℝ) (hn : ∀ i, L i ≠ 0)
    (hproj : ∀ i j, i ≠ j → ∀ c : ℝ, L i ≠ c • L j) :
    ∃ v w : V, ∃ P : Finset (Set ι), P.card = 2 * Fintype.card ι ∧
      (∀ p ∈ P, ∃ s t : ℝ, ∀ i, (i ∈ p → L i (s • v + t • w) < 0) ∧
        (i ∉ p → 0 < L i (s • v + t • w))) ∧
      ∀ i, (P.filter fun p => i ∉ p).card = Fintype.card ι := by
  let ext : Option ι → V →L[ℝ] ℝ := fun i => i.elim 0 L
  have hinj : Function.Injective ext := by
    intro i j he
    cases i with
    | none =>
      cases j with
      | none => rfl
      | some j => exact (hn j he.symm).elim
    | some i =>
      cases j with
      | none => exact (hn i he).elim
      | some j =>
        congr 1
        by_contra ne
        exact hproj i j ne 1 (by simpa using he)
  obtain ⟨w,hw⟩ := exists_crossing_direction ext hinj
  have wn (i : ι) : L i w ≠ 0 := fun h => Option.some_ne_none i
    (@hw (some i) none h)
  let N := fun i => (L i w)⁻¹ • L i
  have ni : Function.Injective N := by
    intro i j he
    by_contra ne
    apply hproj i j ne (L i w * (L j w)⁻¹)
    have hh := congrArg (fun F : V →L[ℝ] ℝ => L i w • F) he
    simpa [N,smul_smul,wn] using hh
  obtain ⟨v,hv⟩ := exists_crossing_direction N ni
  let a := fun i => N i v
  have separated (j : ι) : ∃ d : ℝ, d < a j ∧ ∀ i, a i < a j → a i < d := by
    have ev : ∀ᶠ d in 𝓝[<] (a j), ∀ i, a i < a j → a i < d := by
      apply Filter.eventually_all.mpr
      intro i
      by_cases h : a i < a j
      · exact ((lt_mem_nhds h).filter_mono nhdsWithin_le_nhds).mono fun _ h' _ => h'
      · exact Filter.Eventually.of_forall fun _ h' => (h h').elim
    exact ((show ∀ᶠ d in 𝓝[<] (a j), d < a j from self_mem_nhdsWithin).and ev).exists
  choose d dj sep using separated
  let R := fun j => v + (-d j) • w
  let C := fun j => {i | L i (R j) < 0}
  have calcSign (i j) : L i (R j) = L i w * (a i - d j) := by
    simp only [R,a,N,map_add,map_smul,ContinuousLinearMap.smul_apply,smul_eq_mul]
    field_simp [wn i]
    ring
  have strict (i j) : L i (R j) ≠ 0 := by
    rw [calcSign]
    apply mul_ne_zero (wn i)
    rcases le_or_gt (a j) (a i) with h | h
    · exact sub_ne_zero.mpr ((dj j).trans_le h).ne'
    · exact sub_ne_zero.mpr (sep j i h).ne
  have sign (i j) : i ∈ C j ↔ (L i w < 0 ↔ a j ≤ a i) := by
    change L i (R j) < 0 ↔ _
    rw [calcSign]
    rcases (wn i).lt_or_gt with neg | pos <;> rcases le_or_gt (a j) (a i) with hi | hi
    · simp [neg,hi,mul_neg_of_neg_of_pos neg (sub_pos.mpr ((dj j).trans_le hi))]
    · simp [neg,hi.not_ge,(mul_pos_of_neg_of_neg neg (sub_neg.mpr (sep j i hi))).not_gt]
    · simp [pos.not_gt,hi,(mul_pos pos (sub_pos.mpr ((dj j).trans_le hi))).not_gt]
    · simp [pos.not_gt,hi.not_ge,mul_neg_of_pos_of_neg pos (sub_neg.mpr (sep j i hi))]
  have inj : Function.Injective C := by
    intro j k he
    have test (i) : a j ≤ a i ↔ a k ≤ a i := by
      have hs : (L i w < 0 ↔ a j ≤ a i) ↔ (L i w < 0 ↔ a k ≤ a i) :=
        (sign i j).symm.trans (((show i ∈ C j ↔ i ∈ C k by rw [he])).trans (sign i k))
      by_cases h : L i w < 0
      · simpa [h] using hs
      · simpa only [h,false_iff,not_iff_not] using hs
    exact hv (le_antisymm ((test k).mpr le_rfl) ((test j).mp le_rfl))
  obtain ⟨k,_,max⟩ := Finset.univ.exists_max_image a Finset.univ_nonempty
  have apart (j l) : C j ≠ (C l)ᶜ := by
    intro he
    have hs (i) : k ∈ C i ↔ L k w < 0 := by simpa [max i (Finset.mem_univ _)] using sign k i
    have h : k ∈ C j ↔ k ∉ C l := by rw [he]; rfl
    rw [hs,hs] at h
    exact iff_not_self h
  let code := fun z : Bool × ι => if z.1 then (C z.2)ᶜ else C z.2
  have cinj : Function.Injective code := by
    rintro ⟨b,i⟩ ⟨b',j⟩ he
    cases b <;> cases b' <;> simp only [code,Bool.false_eq_true,if_false,if_true] at he
    · exact Prod.ext rfl (inj he)
    · exact (apart i j he).elim
    · exact (apart j i he.symm).elim
    · exact Prod.ext rfl (inj (compl_injective he))
  let P := Finset.univ.image code
  refine ⟨v,w,P,by simp [P,Finset.card_image_of_injective _ cinj],?_,?_⟩
  · intro p hp
    obtain ⟨⟨b,j⟩,_,rfl⟩ := Finset.mem_image.mp hp
    cases b
    · refine ⟨1,-d j,?_⟩
      intro i
      simp only [one_smul,code,Bool.false_eq_true,if_false]
      exact ⟨fun h => h,fun h => lt_of_le_of_ne (le_of_not_gt h) (strict i j).symm⟩
    · refine ⟨-1,d j,?_⟩
      intro i
      have hsum : (-1 : ℝ) • v + d j • w = -(R j)  := by simp [R,add_comm]
      rw [hsum,map_neg]
      simp only [code,if_true,mem_compl_iff,not_not]
      exact ⟨fun h => neg_lt_zero.mpr (lt_of_le_of_ne (le_of_not_gt h) (strict i j).symm),
        fun h => neg_pos.mpr h⟩
  · intro i
    let pick := fun j => (decide (i ∈ C j),j)
    have pi : Function.Injective pick := fun _ _ h => congrArg Prod.snd h
    have eq : P.filter (fun p => i ∉ p) = Finset.univ.image (code ∘ pick) := by
      ext p
      constructor
      · intro h
        obtain ⟨hp,miss⟩ := Finset.mem_filter.mp h
        obtain ⟨⟨b,j⟩,_,rfl⟩ := Finset.mem_image.mp hp
        refine Finset.mem_image.mpr ⟨j,Finset.mem_univ _,?_⟩
        cases b <;> by_cases hj : i ∈ C j <;> simp_all [code,pick]
      · intro h
        obtain ⟨j,_,rfl⟩ := Finset.mem_image.mp h
        apply Finset.mem_filter.mpr
        refine ⟨Finset.mem_image.mpr ⟨pick j,Finset.mem_univ _,rfl⟩,?_⟩
        by_cases hj : i ∈ C j <;> simp [code,pick,hj]
    rw [eq,Finset.card_image_of_injective _ (cinj.comp pi),Finset.card_univ]

end Schiffer.FiniteList
