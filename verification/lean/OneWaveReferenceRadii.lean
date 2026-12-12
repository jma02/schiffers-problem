import OneWaveBesselIdentities
import OneWaveWiener
import Mathlib.Topology.Baire.Lemmas

/-! # Choosing both annular radii and a common regular readout circle -/

noncomputable section
open Set Filter Topology Metric
namespace OneWave.Reference
open RegularBessel Wiener

private theorem J_nontrivial (n : ℕ) : J n 1 ≠ 0 := by
  intro h
  have hz : Jc n (1:ℂ) = 0 := by simp only [← Complex.ofReal_one,← Jc_ofReal,h,Complex.ofReal_zero]
  have hp := profile_near_one n (s := (1:ℂ)) (by norm_num)
  have hpf : profile n (1:ℂ) ≠ 0 := fun e => by rw [e] at hp; norm_num at hp
  exact (mul_ne_zero (div_ne_zero (pow_ne_zero _ (by norm_num)) (by exact_mod_cast Nat.factorial_ne_zero n))
    (by simpa using hpf) : (1/2:ℂ)^n/(n.factorial:ℂ)*profile n ((1:ℂ)^2) ≠ 0) hz

/-- Every nonempty real interval contains a circle that avoids the zeros of
all integral-order regular Bessel functions simultaneously. -/
theorem exists_readout {a b : ℝ} (hab : a < b) : ∃ t ∈ Ioo a b, ∀ n : ℕ, Jc n t ≠ 0 := by
  let S (n : ℕ) := {x : ℝ | J n x ≠ 0}
  have ho (n : ℕ) : IsOpen (S n) := isOpen_ne.preimage
    (continuous_iff_continuousAt.mpr fun x => (J_analytic n x).continuousAt)
  have hd (n : ℕ) : Dense (S n) := by
    apply dense_iff_inter_open.mpr
    intro U hU hn
    obtain ⟨x,hx⟩ := hn
    by_contra he
    have heq : J n =ᶠ[𝓝 x] 0 := by
      filter_upwards [hU.mem_nhds hx] with y hy
      by_contra hn
      exact he ⟨y,hy,hn⟩
    have hglobal : EqOn (J n) 0 univ :=
      AnalyticOnNhd.eqOn_zero_of_preconnected_of_eventuallyEq_zero
        (fun y _ => J_analytic n y) isPreconnected_univ (mem_univ x) heq
    exact J_nontrivial n (hglobal (mem_univ 1))
  obtain ⟨t,ht,hs⟩ := dense_iff_inter_open.mp (dense_iInter_of_isOpen_nat ho hd) (Ioo a b)
    isOpen_Ioo (nonempty_Ioo.mpr hab)
  exact ⟨t,ht,fun n => by
    have h := mem_iInter.mp hs n
    change J n t ≠ 0 at h
    rw [← Jc_ofReal]
    exact Complex.ofReal_ne_zero.mpr h⟩

def annulus {a b : ℝ} (ha : 0<a) (hab : a<b) : Radii where
  inner := a^2/(4*b)
  outer := 2*b
  positive := by have := ha.trans hab; positivity
  lt_outer := by
    have hb := ha.trans hab
    rw [div_lt_iff₀ (by positivity)]
    nlinarith [sq_lt_sq' (by linarith : -b < a) hab]

def diskRadius {a b : ℝ} (ha : 0<a) (hab : a<b) := 4*b^2/(annulus ha hab).inner

/-- The same choices work on both zero circles for every admissible readout. -/
theorem choose_radii {a b : ℝ} (ha : 0<a) (hab : a<b) :
    let r := annulus ha hab
    let L := diskRadius ha hab
    r.inner < a ∧ b < r.outer ∧ r.outer < L ∧
    ∃ Ls ∈ Ioo (L/2) L, r.outer < Ls ∧ (∀ n, Jc n Ls ≠ 0) ∧
      ∀ j ∈ ({a,b}:Set ℝ), r.inner*r.outer < j^2 ∧ j^2 < r.inner*Ls := by
  let r := annulus ha hab
  let L := diskRadius ha hab
  have hb := ha.trans hab
  have hh : 0 < r.inner := r.positive
  have hlo : r.inner < a := by
    change a^2/(4*b)<a
    rw [div_lt_iff₀ (by positivity)]
    nlinarith [mul_pos ha (sub_pos.mpr hab)]
  have hcost : r.inner*r.outer = a^2/2 := by change a^2/(4*b)*(2*b)=_; field_simp; ring
  have hL : r.inner*L = 4*b^2 := by dsimp [L,diskRadius,r]; field_simp [(annulus ha hab).positive.ne']
  have hLm : r.outer < L/2 := by
    apply (mul_lt_mul_iff_right₀ hh).mp
    change r.inner*r.outer < r.inner*(L/2)
    rw [hcost,← mul_div_assoc,hL]
    nlinarith [sq_lt_sq' (by linarith : -b < a) hab]
  have hbig : 0 < L := by dsimp [L,diskRadius]; positivity
  obtain ⟨Ls,hLs,hn⟩ := exists_readout (show L/2<L by linarith)
  have hbd := mul_lt_mul_of_pos_left hLs.1 hh
  rw [← mul_div_assoc,hL] at hbd
  refine ⟨hlo,by change b<2*b; linarith,hLm.trans (by linarith),Ls,hLs,hLm.trans hLs.1,hn,?_⟩
  intro j hj
  rcases hj with h | hj
  · subst j
    rw [hcost]
    constructor <;> nlinarith [sq_lt_sq' (by linarith : -b < a) hab,sq_pos_of_pos ha]
  · have e := mem_singleton_iff.mp hj
    subst j
    rw [hcost]
    constructor <;> nlinarith [sq_lt_sq' (by linarith : -b < a) hab,sq_pos_of_pos hb]

end OneWave.Reference
