import ReceiverTangent
import ReceiverAlongBound
import ReceiverCrossBound

/-! # A uniform lower bound for three real readings

The incident direction runs around a circle for each label. All circles
meet at angle zero. Measure a displacement on one circle by the length
of the shorter arc. Across circles measure by the sum of the two shorter
arc lengths to the common point.
-/

open Set MeasureTheory
noncomputable section
namespace Schiffer.Receiver

local notation "I" => Icc (-Real.pi) Real.pi
variable {ι : Type*} {P Q : ι → ℝ → ℝ → ℂ}

/-- Conditions on full complex patterns P and their angular derivatives Q. -/
structure Circles (P Q : ι → ℝ → ℝ → ℂ) : Prop where
  angular : ∀ i, Angular (P i)
  tangent : ∀ i, Angular (Q i)
  diff : ∀ i t s, HasDerivAt (fun a => P i a s) (Q i t s) t
  nonzero : ∀ i t, ∃ s, Q i t s ≠ 0
  base : ∀ i j, P i 0 = P j 0
  along : ∀ i, ∀ t ∈ I, ∀ s ∈ I, P i (t+s) = P i t → s = 0
  cross : ∀ i j, i ≠ j → ∀ t ∈ I, ∀ s ∈ I, P i t = P j s → t = 0 ∧ s = 0
  transverse : ∀ i j, i ≠ j → ∀ a b : ℝ, (∀ s, a • Q i 0 s = b • Q j 0 s) →
    a = 0 ∧ b = 0

/-- A single positive constant for all labels, pairs of labels and angles.
The product norm on the readings is the largest absolute difference. -/
def Stable (Y : ι → ℝ → Triple) : Prop :=
  ∃ c : ℝ, 0 < c ∧
    (∀ i, ∀ t ∈ I, ∀ s ∈ I, c * |s| ≤ ‖Y i (t+s) - Y i t‖) ∧
    (∀ i j, i ≠ j → ∀ t ∈ I, ∀ s ∈ I, c * (|t| + |s|) ≤ ‖Y i t - Y j s‖)

private theorem uniform {α : Type*} [Finite α] {D : α → ℝ → Prop}
    (mono : ∀ i c c', c ≤ c' → D i c' → D i c)
    (h : ∀ i, ∃ c : ℝ, 0 < c ∧ D i c) : ∃ c : ℝ, 0 < c ∧ ∀ i, D i c := by
  classical
  cases isEmpty_or_nonempty α with
  | inl => exact ⟨1,one_pos,fun i => isEmptyElim i⟩
  | inr ne =>
    letI := Fintype.ofFinite α
    choose c pos good using h
    obtain ⟨j,_,small⟩ := Finset.exists_min_image Finset.univ c Finset.univ_nonempty
    exact ⟨c j,pos j,fun i => mono i _ _ (small i (Finset.mem_univ i)) (good i)⟩

private theorem to_stable [Finite ι] {Y : ι → ℝ → Triple}
    (along : ∀ i, ∃ c : ℝ, 0 < c ∧ ∀ t ∈ I, ∀ s ∈ I,
      c * |s| ≤ ‖Y i (t+s) - Y i t‖)
    (cross : ∀ i j, i ≠ j → ∃ c : ℝ, 0 < c ∧ ∀ t ∈ I, ∀ s ∈ I,
      c * max |t| |s| ≤ ‖Y i t - Y j s‖) : Stable Y := by
  obtain ⟨a,pa,ha⟩ := uniform (D := fun i c => ∀ t ∈ I, ∀ s ∈ I,
    c * |s| ≤ ‖Y i (t+s) - Y i t‖) (fun _ _ _ le g t ht s hs =>
      (mul_le_mul_of_nonneg_right le (abs_nonneg s)).trans (g t ht s hs)) along
  obtain ⟨b,pb,hb⟩ := uniform (D := fun z : {p : ι × ι // p.1 ≠ p.2} => fun c =>
    ∀ t ∈ I, ∀ s ∈ I, c * max |t| |s| ≤ ‖Y z.val.1 t - Y z.val.2 s‖)
    (fun _ _ _ le g t ht s hs =>
      (mul_le_mul_of_nonneg_right le (le_max_of_le_left (abs_nonneg t))).trans (g t ht s hs))
    (fun z => cross z.val.1 z.val.2 z.property)
  refine ⟨min a (b/2),lt_min pa (by positivity),?_,?_⟩
  · exact fun i t ht s hs => (mul_le_mul_of_nonneg_right (min_le_left _ _)
      (abs_nonneg s)).trans (ha i t ht s hs)
  · intro i j ne t ht s hs
    refine le_trans ?_ (hb ⟨(i,j),ne⟩ t ht s hs)
    calc
      _ ≤ b / 2 * (|t|+|s|) := mul_le_mul_of_nonneg_right (min_le_right _ _) (by positivity)
      _ ≤ b / 2 * (max |t| |s| + max |t| |s|) :=
        mul_le_mul_of_nonneg_left (add_le_add (le_max_left ..) (le_max_right ..)) (by positivity)
      _ = b * max |t| |s| := by ring

/-- For almost every triple the lower estimate holds simultaneously
on all the circles and between any two of them. -/
theorem Circles.stable [Finite ι] (h : Circles P Q) (φ : ℝ) :
    ∀ᵐ y : Triple, Stable (fun i t => read φ y (P i t)) := by
  have nz : ∀ᵐ y : Triple, ∀ i t, read φ y (Q i t) = 0 → ∀ s, Q i t s = 0 :=
    ae_all_iff.mpr fun i => (h.tangent i).detect_zero φ
  have pair : ∀ᵐ y : Triple, ∀ i j, ∀ a b : ℝ,
      a • read φ y (Q i 0) = b • read φ y (Q j 0) → ∀ s, a • Q i 0 s = b • Q j 0 s :=
    ae_all_iff.mpr fun i => ae_all_iff.mpr fun j =>
      (h.tangent i).detect_lines (h.tangent j) φ
  filter_upwards [preserves_all h.angular φ,nz,pair] with y same live lines
  have d (i : ι) (t : ℝ) := read_deriv (P:=P i) (Q:=Q i) φ y t (h.diff i t)
  have smooth (i : ι) := (h.angular i).read_smooth φ y
  apply to_stable
  · intro i
    refine along_bound _ (smooth i) ?_ (fun t ht s hs eq =>
      h.along i t ht s hs ((same i i _ _).mp eq))
    intro t _ eq
    obtain ⟨s,ne⟩ := h.nonzero i t
    exact ne (live i t ((d i t).deriv.symm.trans eq) s)
  · intro i j ne
    exact cross_bound (smooth i).continuous (smooth j).continuous (congrArg _ (h.base i j))
      (fun t ht s hs eq => h.cross i j ne t ht s hs ((same i j t s).mp eq))
      (d i 0) (d j 0) (fun a b eq => h.transverse i j ne a b (lines i j a b eq))

theorem Circles.stable_in_open [Finite ι] (h : Circles P Q) (φ : ℝ)
    {A : Set Triple} (op : IsOpen A) (ne : A.Nonempty) :
    ∃ y ∈ A, Stable (fun i t => read φ y (P i t)) := by
  letI : (volume : Measure (ℝ × ℝ)).IsAddHaarMeasure := Measure.prod.instIsAddHaarMeasure _ _
  letI : (volume : Measure Triple).IsAddHaarMeasure := Measure.prod.instIsAddHaarMeasure _ _
  exact Measure.exists_mem_of_measure_ne_zero_of_ae (op.measure_pos volume ne).ne'
    (ae_restrict_of_ae (h.stable φ))

end Schiffer.Receiver
