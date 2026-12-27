import WaveProjectiveWall
import ProjectiveFinite

/-! # Projective columns from physical angular measurements -/

open Set Metric Schiffer.Receiver
noncomputable section

namespace Schiffer.Wave

/-- Angular far-field data for one fixed obstacle at one frequency. A
single complex-linear observation map reads both the original column and
its angular derivative on the observation circle. -/
structure ColumnData {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    (k : ℝ) (J : Set ℂ) (F : ℂ → E) : Prop where
  analytic : ∀ t, AnalyticAt ℝ (F ∘ ray) t
  represented : ∃ readout : E →ₗ[ℂ] (sphere (0:ℂ) 1 → ℂ), ∀ t : ℝ,
    ∃ (p : Wave ℂ) (u A : ℂ → ℂ), p.k = k ∧ p.d = ray t ∧ p.Solves J u ∧ p.TurnTrace J A ∧
      ∀ ω : sphere (0:ℂ) 1, p.F ω = readout (F (ray t)) ω ∧
        A ω = readout (deriv (F ∘ ray) t) ω

/-- The sound-soft wall makes the physical columns nonzero, projectively
simple and transverse to their complex lines. -/
theorem ColumnData.columns {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    {k : ℝ} {J : Set ℂ} {F : ℂ → E} (data : ColumnData k J F) (compact : IsCompact J)
    (material : (interior J).Nonempty) (conn : IsPreconnected Jᶜ) : Projective.Columns F := by
  obtain ⟨eval,rep⟩ := data.represented
  refine ⟨data.analytic,?_,?_,?_⟩
  · intro e he hzero
    obtain ⟨t,rfl⟩ := exists_ray e he
    obtain ⟨p,u,_,_,_,sol,_,obs⟩ := rep t
    apply (zero_ne_one : (0:ℂ) ≠ 1)
    refine (sol.projective_direction sol compact material conn rfl 0 ?_).2
    intro x hx
    rw [(obs ⟨x,hx⟩).1,hzero,map_zero,Pi.zero_apply,zero_mul]
  · rintro t ⟨c,hc⟩
    obtain ⟨p,u,A,_,_,sol,tr,obs⟩ := rep t
    apply sol.turn_not_proportional tr compact material conn c
    intro x hx
    obtain ⟨field,turn⟩ := obs ⟨x,hx⟩
    rw [turn,hc,map_smul,Pi.smul_apply,smul_eq_mul,field]
  · intro e f he hf c eq
    obtain ⟨t,rfl⟩ := exists_ray e he
    obtain ⟨s,rfl⟩ := exists_ray f hf
    obtain ⟨p,u,_,pk,pd,sol,_,obs⟩ := rep t
    obtain ⟨r,v,_,rk,rd,other,_,obs'⟩ := rep s
    have dir := (sol.projective_direction other compact material conn (rk.trans pk.symm) c (by
      intro x hx
      rw [(obs ⟨x,hx⟩).1,(obs' ⟨x,hx⟩).1,eq,map_smul,Pi.smul_apply,smul_eq_mul])).1
    exact pd.symm.trans (dir.symm.trans rd)

end Schiffer.Wave
