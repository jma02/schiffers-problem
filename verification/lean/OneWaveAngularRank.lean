import WaveTurnWall
import WaveTwoLocal
import OneWaveSmallGaps
import OneWaveCompactDeletion

/-! # Transverse angular responses for any two distinct interiors

The geometric assumptions are those of the exact first list. The
response is taken with the material held fixed. No derivative of the
moving construction appears here.
-/

open Set Metric
open private Schiffer.Wave.subset_one_piece from OneWaveSmallDeletion
open private Schiffer.Wave.component_frontier from WaveTwoLocal
noncomputable section

namespace Schiffer.Wave
variable {p r : Wave ℂ} {J K T : Set ℂ} {v w f g u A B : ℂ → ℂ} {q : ℕ}
  {U : Set (Fin q) ↪o Set ℂ}

theorem TurnTrace.change_record (h : r.TurnTrace J A) (freq : r.k = p.k) (dir : r.d = p.d) :
    p.TurnTrace J A := by
  obtain ⟨z,hz,rad⟩ := h
  have turn : r.turnPlane = p.turnPlane := by funext x; simp only [turnPlane,plane,freq,dir]
  rw [turn,freq] at rad
  refine ⟨z,⟨hz.continuous,hz.zero,hz.analytic,?_,?_⟩,rad⟩
  · intro x hx
    rw [hz.pde x hx,freq]
  · rw [←turn]
    exact hz.decay

/-- A first field and an angular response agreeing outside the greatest
choice force inclusion of the interior in the first material. -/
private theorem turn_subset (hv : p.Solves J v) (hw : p.Solves K w)
    (hf : p.TurnField J f) (hg : p.TurnField K g)
    (hj : IsCompact J) (hk : IsCompact K) (cj : IsPreconnected Jᶜ)
    (classify : p.ClassifiesCompact U u) (obs : OpenObstacle (U univ))
    (gaps : OneWave.Many.SmallGaps p.k U)
    (first : EqOn v w (closure (U univ))ᶜ) (second : EqOn f g (closure (U univ))ᶜ) :
    interior K ⊆ interior J := by
  obtain ⟨t,mat,_⟩ := classify J v hj cj hv
  have base : closure (U ∅) ⊆ J :=
    closure_minimal ((U.monotone (empty_subset t)).trans (mat ▸ interior_subset)) hj.isClosed
  rw [←hv.interior_zero_set hj cj]
  apply interior_mono
  intro x hx
  change v x = 0
  by_contra nz
  have out : x ∈ Jᶜ := fun hin => nz (hv.zero x hin)
  have unequal : v x ≠ w x := fun h => nz (h.trans (hw.zero x hx))
  obtain ⟨O,op,⟨y,hy⟩,sub,zero⟩ := analytic_disagreement hj hk hv hw hf.continuous
    hg.continuous hf.analytic hg.analytic hf.zero hg.zero isClosed_closure first second
    ⟨x,out,Or.inl unequal⟩
  rw [obs.regular] at sub
  obtain ⟨W,pieces,apart,small,cover⟩ := gaps
  let C := connectedComponentIn O y
  have conn : IsConnected C := isConnected_connectedComponentIn_iff.mpr hy
  have co : C ⊆ O := connectedComponentIn_subset _ _
  have site : C ⊆ U univ \ closure (U ∅) :=
    fun z hz => ⟨(sub (co hz)).1,fun h => (sub (co hz)).2 (base h)⟩
  obtain ⟨i,hi⟩ := Schiffer.Wave.subset_one_piece conn W pieces apart (site.trans cover)
  obtain ⟨c,hc⟩ := small i
  obtain ⟨F,inj,fields⟩ := hv.turn_gap hf hj cj (O:=C) (fun _ hz => (sub (co hz)).2)
    op.connectedComponentIn conn.nonempty (fun z hz => zero z (Schiffer.Wave.component_frontier op y hz))
  exact Square.no_four_in_disk p.positive (hi.trans hc) F inj fields

/-- Different interiors give angular returns that are independent even
over the complex numbers. This compares the traces on the physical circle. -/
theorem ClassifiesCompact.turn_independent (classify : p.ClassifiesCompact U u)
    (obs : OpenObstacle (U univ)) (top : p.ClassicalField (closure (U univ)) u)
    (empty : boundedChambers (closure (U univ)) u = ∅)
    (gaps : OneWave.Many.SmallGaps p.k U) (wall : OneWave.Many.SharedWall U)
    (j : J ∈ p.compactList) (k : K ∈ p.compactList) (diff : interior J ≠ interior K)
    (tJ : p.TurnTrace J A) (tK : p.TurnTrace K B)
    (a b : ℂ) (equal : ∀ x ∈ sphere (0:ℂ) 1, a * A x = b * B x) : a = 0 ∧ b = 0 := by
  obtain rfl := classify.turn_scale obs top empty wall j k tJ tK a b equal
  suffices a = 0 from ⟨this,this⟩
  by_contra ha
  apply diff
  obtain ⟨hj,cj,v,hv⟩ := j
  obtain ⟨hk,ck,w,hw⟩ := k
  obtain ⟨f,hf,rf⟩ := tJ
  obtain ⟨g,hg,rg⟩ := tK
  have sv := (hv.extend (by simp) hj).1
  have sw := (hw.extend (by simp) hk).1
  have ev := top.exterior_agreement_compact (by simp) obs empty hj sv
  have ew := top.exterior_agreement_compact (by simp) obs empty hk sw
  have ext := top.turn_cross obs empty hj hk sv sw rf rg a a equal
  have second : EqOn f g (closure (U univ))ᶜ :=
    fun _ h => sub_left_inj.mp (mul_left_cancel₀ ha (ext (subset_closure h)))
  exact Subset.antisymm
    (turn_subset sw sv hg hf hk hj ck classify obs gaps (ew.trans ev.symm) second.symm)
    (turn_subset sv sw hf hg hj hk cj classify obs gaps (ev.trans ew.symm) second)

end Schiffer.Wave
