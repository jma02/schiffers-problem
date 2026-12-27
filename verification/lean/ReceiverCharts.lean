import ReceiverImplicit
import ReceiverThinImage
import Mathlib.Topology.Bases

/-! # Three scalar samples of a two-parameter family

At every regular zero the sensor parameter is locally a differentiable
function of the state. A countable subcover suffices. Three choices of
local function give a map from two variables to three, of null image.
-/

open Set TopologicalSpace MeasureTheory
noncomputable section
namespace Schiffer.Receiver
abbrev State := ℝ × ℝ
abbrev Triple := ℝ × ℝ × ℝ

/-- A countable collection of graphs suffices for all regular zeros. -/
theorem regular_charts {H : State × ℝ → ℝ} (smooth : ContDiff ℝ 1 H) :
    ∃ C : Set (State → ℝ), C.Countable ∧
      ∀ x t, H (x,t) = 0 → deriv (fun s => H (x,s)) t ≠ 0 →
        ∃ g ∈ C, t = g x ∧ DifferentiableAt ℝ g x := by
  let Z := {z : State × ℝ | H z = 0 ∧ deriv (fun s => H (z.1,s)) z.2 ≠ 0}
  choose W g op mem charts using fun z : Z => implicit_graph (x:=z.val.1) (t:=z.val.2)
    (H:=H) smooth.contDiffAt z.property.1 z.property.2
  obtain ⟨I,count,cover⟩ := isOpen_iUnion_countable W op
  refine ⟨g '' I,count.image _,?_⟩
  intro x t zero reg
  have here : (x,t) ∈ ⋃ z, W z := mem_iUnion.mpr ⟨⟨(x,t),zero,reg⟩,mem _⟩
  rw [←cover] at here
  obtain ⟨z,hz,hit⟩ := mem_iUnion₂.mp here
  obtain ⟨eq,diff⟩ := charts z _ hit zero
  exact ⟨g z,mem_image_of_mem _ hz,eq,diff.differentiableAt le_rfl⟩

/-- For any countable collection of graphs the triples simultaneously
hit at the same state form a null set of sensor parameters. -/
theorem triple_null {C : Set (State → ℝ)} (count : C.Countable) :
    volume {s : Triple | ∃ x : State, (∃ g ∈ C, s.1 = g x ∧ DifferentiableAt ℝ g x) ∧
      (∃ g ∈ C, s.2.1 = g x ∧ DifferentiableAt ℝ g x) ∧
      (∃ g ∈ C, s.2.2 = g x ∧ DifferentiableAt ℝ g x)} = 0 := by
  haveI := count.to_subtype
  let F (i : C × C × C) (x : State) : Triple := (i.1.val x,i.2.1.val x,i.2.2.val x)
  let S (i : C × C × C) := {x | DifferentiableAt ℝ (F i) x}
  have null (i) : volume (F i '' S i) = 0 :=
    image_null_of_differentiableOn fun _ hx => (show DifferentiableAt ℝ (F i) _ from hx).differentiableWithinAt
  apply measure_mono_null _ (measure_iUnion_null null)
  rintro ⟨a,b,c⟩ ⟨x,⟨g,hg,h₁,d₁⟩,⟨h,hh,h₂,d₂⟩,⟨j,hj,h₃,d₃⟩⟩
  refine mem_iUnion.mpr ⟨(⟨g,hg⟩,⟨h,hh⟩,⟨j,hj⟩),x,d₁.prodMk (d₂.prodMk d₃),?_⟩
  exact Prod.ext h₁.symm (Prod.ext h₂.symm h₃.symm)

end Schiffer.Receiver
