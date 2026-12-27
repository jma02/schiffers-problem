import WaveJointClassification
import WaveTwoLocal
import OneWaveSmallGaps
import OneWaveCrossExterior

/-!
# Determination of both extended fields on the full plane

The first pattern supplies a common region of nonzero field independent of any
thin additions. Outside the largest choice it is dense, so the second
fields agree there too. Every possible remaining disagreement would fit
into separated small sites, which cannot support both waves.
-/

open Set Metric
noncomputable section
namespace Schiffer.Wave
variable {q : ℕ} {p r : Wave ℂ} {U : Set (Fin q) ↪o Set ℂ} {u : ℂ → ℂ}

private theorem on_fluid {J K : Set ℂ} {v w f g : ℂ → ℂ}
    (classify : p.ClassifiesCompact U u) (obs : ∀ t, OpenObstacle (U t))
    (top : p.ClassicalField (closure (U univ)) u)
    (empty : boundedChambers (closure (U univ)) u = ∅)
    (gaps : OneWave.Many.SmallGaps p.k U) (hk : r.k = p.k) (hd : r.d ≠ p.d)
    (j : J ∈ JointSupports p r v f) (k : K ∈ JointSupports p r w g) :
    ∀ x ∈ Jᶜ, v x = w x ∧ f x = g x := by
  obtain ⟨hj,cj,hv,hf⟩ := j
  obtain ⟨hK,_,hw,hg⟩ := k
  obtain ⟨t,mat,_⟩ := classify J v hj cj hv
  have base : closure (U ∅) ⊆ J := by
    apply closure_minimal _ hj.isClosed
    exact (U.monotone (empty_subset t)).trans (mat ▸ interior_subset)
  have nonempty : (interior J).Nonempty := mat.symm ▸ (obs t).nonempty
  have first : EqOn v w (closure (U univ))ᶜ :=
    (top.exterior_agreement_compact (by simp) (obs univ) empty hj hv).trans
      (top.exterior_agreement_compact (by simp) (obs univ) empty hK hw).symm
  have second : EqOn f g (closure (U univ))ᶜ :=
    (top.cross_exterior (obs univ) empty hj hK hv hw hf hg).mono subset_closure
  obtain ⟨W,pieces,apart,small,cover⟩ := gaps
  apply hv.two_eq_on_fluid hw hf hg hj hK cj nonempty hk hd isClosed_closure
    first second W pieces apart small
  rw [(obs univ).regular]
  exact fun _ hx => cover ⟨hx.1,fun h => hx.2 (base h)⟩

/-- Arbitrary compact competitors, including thin additions, give the
same zero-extended fields for both experiments. -/
theorem ClassifiesCompact.joint (classify : p.ClassifiesCompact U u)
    (obs : ∀ t, OpenObstacle (U t)) (top : p.ClassicalField (closure (U univ)) u)
    (empty : boundedChambers (closure (U univ)) u = ∅)
    (gaps : OneWave.Many.SmallGaps p.k U) (hk : r.k = p.k) (hd : r.d ≠ p.d) :
    JointDetermination p r := by
  intro J K v w f g j k
  have left := on_fluid classify obs top empty gaps hk hd j k
  have right := on_fluid classify obs top empty gaps hk hd k j
  have both (x : ℂ) : v x = w x ∧ f x = g x := by
    by_cases a : x ∈ J
    · by_cases b : x ∈ K
      · exact ⟨(j.2.2.1.zero x a).trans (k.2.2.1.zero x b).symm,
          (j.2.2.2.zero x a).trans (k.2.2.2.zero x b).symm⟩
      · exact ⟨(right x b).1.symm,(right x b).2.symm⟩
    · exact left x a
  exact ⟨funext fun x => (both x).1,funext fun x => (both x).2⟩

end Schiffer.Wave
