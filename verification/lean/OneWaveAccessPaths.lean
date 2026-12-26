import Mathlib.Analysis.Complex.ReImTopology
import Mathlib.Analysis.Convex.PathConnected
import Mathlib.Analysis.Normed.Module.Convex
import Mathlib.Topology.Baire.CompleteMetrizable
import Mathlib.Topology.Baire.Lemmas

/-! # Finite polygonal paths avoiding countably many points

In an open connected planar region we can join a finite family of observation
points to one anchor by finitely many segments. The vertices belong to a
specified open dense subset, and every segment avoids the forbidden set.
-/

open Set Metric Topology
open scoped Classical
noncomputable section

namespace OneWave.Many

/-- Points off the real line through the two specified points. -/
private def offLine (p z : ℂ) : Set ℂ :=
  (fun w : ℂ => ((w - p) / (z - p)).im) ⁻¹' ({0}ᶜ : Set ℝ)

private theorem isOpen_offLine (p z : ℂ) : IsOpen (offLine p z) :=
  isOpen_compl_singleton.preimage
    (Complex.continuous_im.comp ((continuous_id.sub continuous_const).div_const _))

private theorem dense_offLine {p z : ℂ} (hne : z ≠ p) : Dense (offLine p z) := by
  have h := (Homeomorph.mulRight₀ (z - p) (sub_ne_zero.mpr hne)).symm.isOpenMap
  apply (dense_compl_singleton (0 : ℝ)).preimage
  simpa only [Function.comp_def, Homeomorph.mulRight₀_symm_apply, div_eq_mul_inv] using
    Complex.isOpenMap_im.comp (h.comp (isOpenMap_sub_right p))

private theorem notMem_segment_of_offLine {p z w : ℂ} (hne : z ≠ p)
    (hw : w ∈ offLine p z) : z ∉ segment ℝ p w := by
  change ((w - p) / (z - p)).im ≠ 0 at hw
  rw [segment_eq_image_lineMap]
  rintro ⟨t, _, ht⟩
  rw [AffineMap.lineMap_apply_module'] at ht
  have ht' : t • (w - p) = z - p := eq_sub_of_add_eq ht
  have ht0 : t ≠ 0 := by
    rintro rfl
    exact sub_ne_zero.mpr hne (by simpa using ht'.symm)
  have hone : t • ((w - p) / (z - p)) = (1 : ℂ) := by
    rw [Complex.real_smul, ← mul_div_assoc, ← Complex.real_smul, ht', div_self (sub_ne_zero.mpr hne)]
  have hij := congrArg Complex.im hone
  rw [Complex.smul_im, smul_eq_mul, Complex.one_im] at hij
  exact hw ((mul_eq_zero.mp hij).resolve_left ht0)

private theorem detour {N Z : Set ℂ} (hN : IsOpen N) (hZ : Z.Countable)
    (hd : Disjoint N Z) {c p q : ℂ} {r : ℝ}
    (hp : p ∈ ball c r ∩ N) (hq : q ∈ ball c r ∩ N) :
    ∃ w ∈ ball c r ∩ N, segment ℝ p w ⊆ ball c r \ Z ∧
      segment ℝ q w ⊆ ball c r \ Z := by
  haveI : Countable Z := hZ.to_subtype
  have hne {b : ℂ} (hb : b ∈ N) (z : Z) : (z : ℂ) ≠ b := by
    rintro h
    exact Set.disjoint_left.mp hd hb (h ▸ z.property)
  let U (z : Z) := offLine p z ∩ offLine q z
  have hdense : Dense (⋂ z, U z) := by
    apply dense_iInter_of_isOpen
    · exact fun z => (isOpen_offLine p z).inter (isOpen_offLine q z)
    · exact fun z => (dense_offLine (hne hp.2 z)).inter_of_isOpen_right
        (dense_offLine (hne hq.2 z)) (isOpen_offLine q z)
  obtain ⟨w, hall, hw⟩ := hdense.exists_mem_open (isOpen_ball.inter hN) ⟨p,hp⟩
  have avoid {b : ℂ} (hb : b ∈ ball c r ∩ N) (h : ∀ z : Z, w ∈ offLine b z) :
      segment ℝ b w ⊆ ball c r \ Z := by
    intro z hz
    refine ⟨(convex_ball c r).segment_subset hb.1 hw.1 hz, fun hbad => ?_⟩
    exact notMem_segment_of_offLine (hne hb.2 ⟨z,hbad⟩) (h ⟨z,hbad⟩) hz
  exact ⟨w,hw,avoid hp (fun z => (mem_iInter.mp hall z).1),
    avoid hq (fun z => (mem_iInter.mp hall z).2)⟩

/-- A finite set of admissible segments sufficient to connect one target. -/
private def Reach (Ω N Z : Set ℂ) (a b : ℂ) : Prop :=
  ∃ P : Finset (ℂ × ℂ),
    (∀ e ∈ P, e.1 ∈ N ∧ e.2 ∈ N ∧ segment ℝ e.1 e.2 ⊆ Ω \ Z) ∧
    ∀ G : Set ℂ, a ∈ G → (∀ e ∈ P, segment ℝ e.1 e.2 ⊆ G) → JoinedIn G a b

private theorem Reach.extend {Ω N Z : Set ℂ} {a b w : ℂ} (h : Reach Ω N Z a b)
    (hb : b ∈ N) (hw : w ∈ N) (he : segment ℝ b w ⊆ Ω \ Z) :
    Reach Ω N Z a w := by
  obtain ⟨P,hP,link⟩ := h
  refine ⟨insert (b,w) P, ?_, ?_⟩
  · intro e h
    rcases Finset.mem_insert.mp h with rfl | h
    · exact ⟨hb,hw,he⟩
    · exact hP e h
  · intro G ha hG
    exact (link G ha (fun e h => hG e (Finset.mem_insert_of_mem h))).trans
      (JoinedIn.of_segment_subset (hG (b,w) (Finset.mem_insert_self _ _)))

/-- Finite polygonal access to all the specified sites. Every set containing the
anchor and the chosen segments also connects the anchor to each site. -/
theorem finite_access_paths {ι : Type*} [Finite ι] {Ω N Z : Set ℂ} {a : ℂ} (x : ι → ℂ)
    (hΩ : IsOpen Ω) (hc : IsPreconnected Ω) (hN : IsOpen N) (hsub : N ⊆ Ω)
    (hdense : Ω ⊆ closure N) (hZ : Z.Countable) (hdis : Disjoint N Z)
    (ha : a ∈ N) (hx : ∀ i, x i ∈ N) :
    ∃ P : Finset (ℂ × ℂ),
      (∀ e ∈ P, e.1 ∈ N ∧ e.2 ∈ N ∧ segment ℝ e.1 e.2 ⊆ Ω \ Z) ∧
      ∀ G : Set ℂ, a ∈ G → (∀ e ∈ P, segment ℝ e.1 e.2 ⊆ G) →
        ∀ i, JoinedIn G a (x i) := by
  let R := {b | b ∈ N → Reach Ω N Z a b}
  have spread {c : ℂ} {r : ℝ} (hball : ball c r ⊆ Ω) {p : ℂ}
      (hp : p ∈ ball c r ∩ N) (hreach : Reach Ω N Z a p) : ball c r ⊆ R := by
    intro q hq hqN
    obtain ⟨w,hw,hpw,hqw⟩ := detour hN hZ hdis hp ⟨hq,hqN⟩
    have inc : ball c r \ Z ⊆ Ω \ Z := Set.diff_subset_diff_left hball
    apply (hreach.extend hp.2 hw.2 (hpw.trans inc)).extend hw.2 hqN
    rw [segment_symm]
    exact hqw.trans inc
  have far : a ∈ interior R := by
    obtain ⟨r,hr,hball⟩ := Metric.mem_nhds_iff.mp (hΩ.mem_nhds (hsub ha))
    have hreach : Reach Ω N Z a a := ⟨∅, by simp, fun G h _ => JoinedIn.refl h⟩
    exact isOpen_ball.subset_interior_iff.mpr
      (spread hball ⟨mem_ball_self hr,ha⟩ hreach) (mem_ball_self hr)
  have cover : Ω ⊆ interior R := by
    apply hc.subset_of_closure_inter_subset isOpen_interior ⟨a,hsub ha,far⟩
    intro c hc'
    obtain ⟨r,hr,hball⟩ := Metric.mem_nhds_iff.mp (hΩ.mem_nhds hc'.2)
    obtain ⟨p,hpB,hpR⟩ := mem_closure_iff.mp hc'.1 _ isOpen_ball (mem_ball_self hr)
    obtain ⟨q,⟨hqB,hqR⟩,hqN⟩ := mem_closure_iff.mp (hdense (hball hpB))
      _ (isOpen_ball.inter isOpen_interior) ⟨hpB,hpR⟩
    exact isOpen_ball.subset_interior_iff.mpr
      (spread hball ⟨hqB,hqN⟩ (interior_subset hqR hqN)) (mem_ball_self hr)
  have allSites (i : ι) : Reach Ω N Z a (x i) := interior_subset (cover (hsub (hx i))) (hx i)
  choose P hgood hlink using allSites
  letI := Fintype.ofFinite ι
  refine ⟨Finset.univ.biUnion P, ?_, ?_⟩
  · intro e he
    obtain ⟨i,_,hei⟩ := Finset.mem_biUnion.mp he
    exact hgood i e hei
  · intro G haG hG i
    exact hlink i G haG (fun e he => hG e (Finset.mem_biUnion.mpr ⟨i,Finset.mem_univ i,he⟩))

end OneWave.Many
