import OneWaveAngularRank
import ProblemOneSource
import ReceiverStability
import ReceiverRotation

/-!
# The angular curves for the exact first list

The hypotheses below concern forward experiments on an individual
fixed solid. In particular they do not assume that two incident waves
or two different obstacles can be distinguished.
-/

open Set Metric Schiffer.Receiver
noncomputable section
namespace Schiffer.Wave

/-- P(t,s) is the far field at receiver angle s when the input has
turned by t radians from the original direction. Q(t,s) is the response
to the differentiated incident wave on that same fixed material. -/
structure AngularData (p : Wave ℂ) (J : Set ℂ) (P Q : ℝ → ℝ → ℂ) : Prop where
  values : Angular P
  tangents : Angular Q
  derivative : ∀ t s, HasDerivAt (fun a => P a s) (Q t s) t
  experiments : ∀ t, ∃ (r : Wave ℂ) (A : ℂ → ℂ),
    r.k = p.k ∧ r.d = p.d * ray t ∧ J ∈ r.compactList ∧
      r.TurnTrace J A ∧ P t = r.F ∘ ray ∧ Q t = A ∘ ray

variable {p : Wave ℂ} {D J K : Set ℂ} {P Q R S : ℝ → ℝ → ℂ} {u : ℂ → ℂ}

theorem AngularData.base (h : p.AngularData (closure D) P Q) (obs : OpenObstacle D)
    (field : p.ClassicalField (closure D) u) : P 0 = p.F ∘ ray := by
  obtain ⟨r,_,freq,dir,⟨compact,_,v,hv⟩,_,val,_⟩ := h.experiments 0
  simp only [ray_zero,mul_one] at dir
  have pat := Solves.forward_pattern obs.solid (hv.extend (by simp) compact).1
    (field.extend (by simp) compact).1 freq dir
  rw [val]
  exact funext fun s => pat (show ray s ∈ sphere (0:ℂ) 1 by simp)

theorem AngularData.compare (h : p.AngularData J P Q) (g : p.AngularData K R S)
    (id : p.IdentifiesSecond) (j : J ∈ p.compactList) (k : K ∈ p.compactList)
    (t s : ℝ) (eq : P t = R s) :
    p.d * ray s = p.d * ray t ∧ (p.d * ray t ≠ p.d → interior J = interior K) := by
  obtain ⟨r,_,fr,dr,jr,_,vr,_⟩ := h.experiments t
  obtain ⟨w,_,fw,dw,kw,_,vw,_⟩ := g.experiments s
  rw [vr,vw] at eq
  have pat (x : ℂ) (hx : x ∈ sphere (0:ℂ) 1) : 1 * r.F x = 1 * w.F x := by
    obtain ⟨a,rfl⟩ := exists_ray x (by simpa using hx)
    rw [one_mul,one_mul]
    exact congrFun eq a
  obtain ⟨dir,_,_,mat⟩ := id ⟨j,jr⟩ ⟨k,kw⟩ fr fw 1 1 one_ne_zero pat
  exact ⟨dw.symm.trans (dir.trans dr),fun ne => (mat (dr.trans_ne ne)).1⟩

theorem AngularData.at_zero (h : p.AngularData J P Q) :
    ∃ A, p.TurnTrace J A ∧ Q 0 = A ∘ ray := by
  obtain ⟨r,A,freq,dir,_,trace,_,val⟩ := h.experiments 0
  exact ⟨A,trace.change_record freq (by simpa using dir),val⟩

variable {q : ℕ} {U : Set (Fin q) ↪o Set ℂ}

/-- Here the nonzero tangent, the single common point and independence
of each pair of tangents all follow from the scattering experiments. -/
theorem ClassifiesCompact.circles (classify : p.ClassifiesCompact U u)
    (obs : ∀ i, OpenObstacle (U i)) (fields : ∀ i, p.ClassicalField (closure (U i)) u)
    (empty : boundedChambers (closure (U univ)) u = ∅) (gaps : OneWave.Many.SmallGaps p.k U)
    (wall : OneWave.Many.SharedWall U) {V W : Set (Fin q) → ℝ → ℝ → ℂ}
    (data : ∀ i, p.AngularData (closure (U i)) (V i) (W i)) : Circles V W := by
  have mem (i) : closure (U i) ∈ p.compactList :=
    ⟨(obs i).solid.compact,(obs i).exterior.2,u,fields i⟩
  have diff (i j) (ne : i ≠ j) : interior (closure (U i)) ≠ interior (closure (U j)) := by
    rw [(obs i).regular,(obs j).regular]
    exact U.injective.ne ne
  have id := (classify.source (obs univ) (fields univ) empty wall).identifies
    (fun _ fr dir => classify.joint obs (fields univ) empty gaps fr dir)
  have base (i) := (data i).base (obs i) (fields i)
  refine ⟨fun i => (data i).values,fun i => (data i).tangents,fun i => (data i).derivative,
    ?_,fun i j => (base i).trans (base j).symm,?_,?_,?_⟩
  · intro i t
    obtain ⟨r,A,_,_,_,tr,_,val⟩ := (data i).experiments t
    rw [val]
    by_contra! all
    apply one_ne_zero (α:=ℂ)
    apply classify.turn_scale (obs univ) (fields univ) empty wall (mem i) (mem i) tr tr
    intro x hx
    obtain ⟨a,rfl⟩ := exists_ray x (by simpa using hx)
    simpa using all a
  · intro i t _ s hs eq
    exact turn_step p.unit t s hs
      ((data i).compare (data i) id (mem i) (mem i) (t+s) t eq).1.symm
  · intro i j ne t ht s hs eq
    obtain ⟨dir,mat⟩ := (data i).compare (data j) id (mem i) (mem j) t s eq
    have fix : p.d * ray t = p.d := by_contra fun h => diff i j ne (mat h)
    exact ⟨turn_base p.unit t ht fix,turn_base p.unit s hs (dir.trans fix)⟩
  · intro i j ne a b eq
    obtain ⟨A,trA,va⟩ := (data i).at_zero
    obtain ⟨B,trB,vb⟩ := (data j).at_zero
    have agree (x : ℂ) (hx : x ∈ sphere (0:ℂ) 1) : (a:ℂ) * A x = (b:ℂ) * B x := by
      obtain ⟨s,rfl⟩ := exists_ray x (by simpa using hx)
      simpa only [va,vb,Function.comp_apply,Complex.real_smul] using eq s
    obtain ⟨ha,hb⟩ := classify.turn_independent (obs univ) (fields univ) empty gaps wall
      (mem i) (mem j) (diff i j ne) trA trB a b agree
    exact ⟨Complex.ofReal_eq_zero.mp ha,Complex.ofReal_eq_zero.mp hb⟩

end Schiffer.Wave
