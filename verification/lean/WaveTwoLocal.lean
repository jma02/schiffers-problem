import OneWaveSquareRank
import OneWaveSmallDeletion
import WaveTwoDisagreement
import WaveTwoGap
import WaveTwoComparison

/-! # Local restrictions on a pair of measurements

A nonempty region where both total fields have zero trace cannot be
covered by finitely many separated compact pieces of radius at most 4/k.
The pieces constrain the possible disagreement, not the full experiment.
-/

open Set Metric Filter Topology
open private Schiffer.Wave.subset_one_piece from OneWaveSmallDeletion
noncomputable section

namespace Schiffer.Wave
variable {p r : Wave ℂ} {J K T O : Set ℂ} {v w f g : ℂ → ℂ}

private theorem component_frontier (op : IsOpen O) (x : ℂ) :
    frontier (connectedComponentIn O x) ⊆ frontier O := by
  intro z hz
  refine ⟨closure_mono (connectedComponentIn_subset _ _) hz.1,fun inside => hz.2 ?_⟩
  obtain ⟨a,ha,ha'⟩ := mem_closure_iff.mp hz.1 _ op.connectedComponentIn
    (mem_connectedComponentIn (interior_subset inside))
  rw [op.connectedComponentIn.interior_eq,connectedComponentIn_eq ha',← connectedComponentIn_eq ha]
  exact mem_connectedComponentIn (interior_subset inside)

/-- The common Dirichlet gap may have an arbitrary boundary and need
not be connected. In fact every one of its components must be large. -/
theorem Solves.no_small_two_gap {ι : Type*} [Finite ι]
    (hv : p.Solves J v) (hf : r.Solves J f)
    (compact : IsCompact J) (conn : IsPreconnected Jᶜ) (material : (interior J).Nonempty)
    (hk : r.k = p.k) (hd : r.d ≠ p.d)
    (sub : O ⊆ Jᶜ) (op : IsOpen O) (ne : O.Nonempty)
    (zero : ∀ x ∈ frontier O, v x = 0 ∧ f x = 0)
    (W : ι → Set ℂ) (pieces : ∀ i, IsCompact (W i))
    (apart : Pairwise fun i j => Disjoint (W i) (W j))
    (small : ∀ i, ∃ c, W i ⊆ closedBall c (4/p.k)) (cover : O ⊆ ⋃ i, W i) : False := by
  obtain ⟨x,hx⟩ := ne
  let C := connectedComponentIn O x
  have connected : IsConnected C := isConnected_connectedComponentIn_iff.mpr hx
  have inside : C ⊆ O := connectedComponentIn_subset _ _
  obtain ⟨i,hi⟩ := Schiffer.Wave.subset_one_piece connected W pieces apart (inside.trans cover)
  obtain ⟨c,hc⟩ := small i
  obtain ⟨F,inj,fields⟩ := hv.two_gap hf compact conn material hk hd (inside.trans sub)
    op.connectedComponentIn connected.nonempty (fun z hz => zero z (component_frontier op x hz))
  exact Square.no_four_in_disk p.positive (hi.trans hc) F inj fields

/-- A common exterior value propagates through all changeable pieces.
There is no smoothness hypothesis on either compact material set. -/
theorem Solves.two_eq_on_fluid {ι : Type*} [Finite ι]
    (hv : p.Solves J v) (hw : p.Solves K w) (hf : r.Solves J f) (hg : r.Solves K g)
    (hj : IsCompact J) (hK : IsCompact K) (conn : IsPreconnected Jᶜ)
    (material : (interior J).Nonempty) (hk : r.k = p.k) (hd : r.d ≠ p.d)
    (closed : IsClosed T) (eq₁ : EqOn v w Tᶜ) (eq₂ : EqOn f g Tᶜ)
    (W : ι → Set ℂ) (pieces : ∀ i, IsCompact (W i))
    (apart : Pairwise fun i j => Disjoint (W i) (W j))
    (small : ∀ i, ∃ c, W i ⊆ closedBall c (4/p.k)) (cover : interior T \ J ⊆ ⋃ i, W i) :
    ∀ x ∈ Jᶜ, v x = w x ∧ f x = g x := by
  intro x hx
  by_contra! unequal
  have diff : v x ≠ w x ∨ f x ≠ g x := or_iff_not_imp_left.mpr (fun h => unequal (not_not.mp h))
  obtain ⟨O,op,ne,sub,zero⟩ := two_disagreement hj hK hv hw hf hg closed eq₁ eq₂ ⟨x,hx,diff⟩
  exact hv.no_small_two_gap hf hj conn material hk hd (fun _ hz => (sub hz).2) op ne zero
    W pieces apart small (sub.trans cover)

/-- A one-sided enclosure test. Only the added portion of the
enclosure must be covered by the small pieces. -/
theorem two_enclosure_subset {D E : Set ℂ} {ι : Type*} [Finite ι]
    (hk : r.k = p.k) (hd : r.d ≠ p.d)
    (dp : D ∈ p.openList) (dr : D ∈ r.openList)
    (ep : E ∈ p.openList) (er : E ∈ r.openList)
    (compact : IsCompact T) (sub : E ⊆ T) (conn : IsPreconnected (closure D ∪ T)ᶜ)
    (W : ι → Set ℂ) (pieces : ∀ i, IsCompact (W i))
    (apart : Pairwise fun i j => Disjoint (W i) (W j))
    (small : ∀ i, ∃ c, W i ⊆ closedBall c (4/p.k)) (cover : T \ closure D ⊆ ⋃ i, W i) :
    E ⊆ D := by
  rw [←dp.1.regular]
  apply ep.1.isOpen.subset_interior_iff.mpr
  by_contra diff
  obtain ⟨O,domain,inside⟩ := comparison_in_compact dp.1 ep.1 diff compact sub conn
  obtain ⟨v,hv⟩ := dp.2
  obtain ⟨w,hw⟩ := ep.2
  obtain ⟨f,hf⟩ := dr.2
  obtain ⟨g,hg⟩ := er.2
  have a := (hv.extend (by simp) dp.1.solid.compact).1
  have b := (hf.extend (by simp) dp.1.solid.compact).1
  have av := domain.boundary p _ _ a (hw.extend (by simp) ep.1.solid.compact).1
  have bf := domain.boundary r _ _ b (hg.extend (by simp) er.1.solid.compact).1
  exact a.no_small_two_gap b dp.1.solid.compact dp.1.exterior.2
    (by rw [dp.1.regular]; exact dp.1.nonempty) hk hd domain.subset domain.isOpen domain.nonempty
    (fun z hz => ⟨av z hz,bf z hz⟩) W pieces apart small
    (fun _ hz => cover ⟨inside hz,domain.subset hz⟩)

/-- Every two distinct directions at the same wavenumber distinguish
all open obstacles contained in a common disk of radius 4/k. -/
theorem two_open_in_disk (hk : r.k = p.k) (hd : r.d ≠ p.d) (c : ℂ) :
    {D ∈ p.openList ∩ r.openList | D ⊆ closedBall c (4/p.k)}.Subsingleton := by
  have incl {D E : Set ℂ} (dp : D ∈ p.openList) (dr : D ∈ r.openList)
      (ep : E ∈ p.openList) (er : E ∈ r.openList)
      (d : D ⊆ closedBall c (4/p.k)) (e : E ⊆ closedBall c (4/p.k)) : E ⊆ D := by
    rw [←dp.1.regular]
    apply ep.1.isOpen.subset_interior_iff.mpr
    by_contra diff
    obtain ⟨O,sub,op,ne,small,zero⟩ :=
      two_comparison dp.1 ep er diff (closure_minimal d isClosed_closedBall) e
    obtain ⟨u,hu⟩ := dp.2
    obtain ⟨v,hv⟩ := dr.2
    obtain ⟨F,inj,fields⟩ := hu.two_gap hv dp.1 hk hd sub op ne (zero u v hu hv)
    exact Square.no_four_in_disk p.positive small F inj fields
  rintro D ⟨⟨dp,dr⟩,d⟩ E ⟨⟨ep,er⟩,e⟩
  exact Subset.antisymm (incl ep er dp dr e d) (incl dp dr ep er d e)

end Schiffer.Wave
