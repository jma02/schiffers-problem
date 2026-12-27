import ProblemOneSeparation

/-! # An unknown second direction and an unknown complex multiplier

The second recording consists of the full complex far field multiplied by
one unknown nonzero constant. The angle can also be unknown. At the original
frequency the only possible ambiguity among regular closed obstacles is a
repeated direction. Arbitrary compact competitors retain the same interior.
-/

open Set Metric
noncomputable section
namespace Schiffer
namespace Wave

private theorem compact_of_same_data {r s : Wave ℂ} {K : Set ℂ}
    (hs : K ∈ s.compactList) (hk : s.k = r.k) (hd : s.d = r.d)
    (eq : EqOn r.F s.F (sphere (0:ℂ) 1)) : K ∈ r.compactList := by
  obtain ⟨hK,conn,v,hv⟩ := hs
  obtain ⟨sol,exp⟩ := hv.extend (by simp) hK
  have field : r.Solves K _ := sol.of_same_data hk.symm hd.symm eq
  exact ⟨hK,conn,_,field.classicalField hK.isClosed (exp.of_same_data hk.symm hd.symm eq)⟩

/-- The direction and scale are unrestricted parameters of each proposed
explanation. Only the wavenumber and the full recorded functions are given. -/
def IdentifiesSecond (p : Wave ℂ) : Prop :=
  ∀ ⦃r s : Wave ℂ⦄ ⦃J K : Set ℂ⦄, J ∈ p.compactList ∩ r.compactList →
    K ∈ p.compactList ∩ s.compactList → r.k = p.k → s.k = p.k →
    ∀ a b : ℂ, a ≠ 0 → (∀ x ∈ sphere (0:ℂ) 1, a * r.F x = b * s.F x) →
      s.d = r.d ∧ a = b ∧ EqOn r.F s.F (sphere (0:ℂ) 1) ∧
        (r.d ≠ p.d → interior J = interior K ∧
          (J = closure (interior J) → K = closure (interior K) → J = K))

theorem DeterminesSource.identifies {p : Wave ℂ} (source : p.DeterminesSource)
    (det : ∀ r : Wave ℂ, r.k = p.k → r.d ≠ p.d → p.JointDetermination r) :
    p.IdentifiesSecond := by
  intro r s J K j k fr fs a b ha readout
  have freq := fs.trans fr.symm
  obtain ⟨dir,ab,same⟩ := source j k freq a b ha readout
  refine ⟨dir,ab,same,?_⟩
  intro turn
  have agree := (det r fr turn).same_interior j ⟨k.1,compact_of_same_data k.2 freq dir same⟩
  exact ⟨agree,fun regJ regK => regJ.trans ((congrArg closure agree).trans regK.symm)⟩

end Wave

/-- For arbitrarily large exact first fibers, even the second direction
and the overall complex scale can be inferred from the measured patterns.
The first wave is prescribed, and the first pattern is chosen before any
parameter of the second experiment. -/
theorem problem_one_unknown_source (k : ℝ) (hk : 0 < k) (d : ℂ) (hd : ‖d‖ = 1)
    (q : ℕ) (hq : 0 < q) :
    ∃ F : ℂ → ℂ, let p : Wave ℂ := ⟨k,hk,d,hd,F⟩
      (∃ w, ‖w‖ = 1 ∧ F w ≠ 0) ∧
      p.regularCompactList.Finite ∧ p.regularCompactList.ncard = 2^q ∧
      p.regularCompactList = p.measured ∧ p.openList.ncard = 2^q ∧
      p.exceptional = {d} ∧ p.DeterminesSource ∧ p.IdentifiesSecond ∧
      ∀ r : Wave ℂ, r.k = k → r.d ≠ d → p.JointInterval r := by
  obtain ⟨F,_,_,_,nz,_,card,meas,reg,fin,num,_,ex,source,second⟩ :=
    problem_one_separation k hk d hd q hq
  exact ⟨F,nz,fin,num,reg.trans meas.symm,card,ex,source,
    source.identifies (fun r fr turn => (second r fr turn).1),
    fun r fr turn => (second r fr turn).2.1⟩

end Schiffer
