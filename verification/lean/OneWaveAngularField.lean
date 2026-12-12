import OneWaveDiskAtInfinity

/-! # Outgoing angular data on a circle and separated-window bounds -/

namespace OneWave.DiskGeometry
open Real Set Metric Filter AddCircle
open scoped Topology ComplexConjugate BigOperators
noncomputable section
local instance : Fact (0 < 2*π) := ⟨by positivity⟩

/-- Signed Hankel convention in the quotient cancels the sign in the signed
cylindrical wave; this leaves precisely H_|k|(r)e^(ikθ)/H_|k|(t). -/
def signedRadial (H : ℕ → ℂ → ℂ) : ℤ → ℝ → ℂ
  | .ofNat n,t => H n t
  | .negSucc n,t => (-1:ℂ)^(n+1)*H (n+1) t

def angularTerm (H : ℕ → ℂ → ℂ) (t : ℝ) (c : ℤ → ℂ) (y : ℂ) (k : ℤ) (x : ℂ) :=
  (c k/signedRadial H k t)*signedCylindrical H k (x-y)

def angularField (H : ℕ → ℂ → ℂ) (t : ℝ) (c : ℤ → ℂ) (y x : ℂ) :=
  ∑' k, angularTerm H t c y k x

theorem norm_signedRadial (H : ℕ → ℂ → ℂ) (k : ℤ) (t : ℝ) :
    ‖signedRadial H k t‖ = ‖H k.natAbs t‖ := by
  cases k with
  | ofNat n => rfl
  | negSucc n => simp [signedRadial]

theorem norm_signedCylindrical (H : ℕ → ℂ → ℂ) (k : ℤ) {z : ℂ} (hz : z ≠ 0) :
    ‖signedCylindrical H k z‖ = ‖H k.natAbs ‖z‖‖ := by
  cases k with
  | ofNat n => simp [signedCylindrical,cylindrical_eq_phase,angularUnit_norm hz]
  | negSucc n =>
    have hc : conj z ≠ 0 := (map_ne_zero (starRingEnd ℂ)).mpr hz
    simp [signedCylindrical,lowerCylindrical,cylindrical_eq_phase,angularUnit_norm hc]

theorem norm_angularTerm (H : ℕ → ℂ → ℂ) (t : ℝ) (c : ℤ → ℂ) (y : ℂ) (k : ℤ)
    {x : ℂ} (hx : x ≠ y) :
    ‖angularTerm H t c y k x‖ = ‖c k‖ * ‖H k.natAbs (dist x y)/H k.natAbs t‖ := by
  rw [angularTerm,norm_mul,norm_div,norm_signedRadial,norm_signedCylindrical H k (sub_ne_zero.mpr hx),norm_div,dist_eq_norm]
  ring

theorem HankelAnalytic.summable_field {H : ℕ → ℂ → ℂ} (h : HankelAnalytic H)
    {t : ℝ} (ht : 0 < t) {c : ℤ → ℂ} (hc : Summable c) {y x : ℂ} (hr : t ≤ dist x y) :
    Summable (fun k => angularTerm H t c y k x) := by
  obtain ⟨K,_,bounded⟩ := h.real_bound (T:=dist x y) ht
  apply (hc.norm.mul_right K).of_norm_bounded
  intro k
  rw [norm_angularTerm _ _ _ _ _ (dist_pos.mp (ht.trans_le hr))]
  exact mul_le_mul_of_nonneg_left (bounded _ _ ⟨hr,le_rfl⟩) (norm_nonneg _)

/-- Local uniform convergence of emission on every compact annulus over
the whole closed exterior. -/
theorem HankelAnalytic.field_uniform {H : ℕ → ℂ → ℂ} (h : HankelAnalytic H)
    {t T : ℝ} (ht : 0 < t) {c : ℤ → ℂ} (hc : Summable c) (y : ℂ) :
    TendstoUniformlyOn (fun s : Finset ℤ => fun x => ∑ k ∈ s, angularTerm H t c y k x)
      (angularField H t c y) atTop {x | dist x y ∈ Icc t T} := by
  obtain ⟨K,_,bound⟩ := h.real_bound (T:=T) ht
  apply tendstoUniformlyOn_tsum (hc.norm.mul_right K)
  intro k x hx
  rw [norm_angularTerm _ _ _ _ _ (dist_pos.mp (ht.trans_le hx.1))]
  exact mul_le_mul_of_nonneg_left (bound _ _ hx) (norm_nonneg _)

theorem HankelOutgoing.far_order_bound {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    {t : ℝ} (ht : 0 < t) (ht' : t ≤ 1) {c : ℝ} (hc : 0 < c)
    (low : ∀ n : ℕ, c*(n.factorial:ℝ)/t^(n+1) ≤ ‖H (n+1) t‖) :
    ∃ K ≥ 0, ∀ R ≥ (32:ℝ), ∀ k : ℤ, ∀ j ∈ ({k-1,k,k+1}:Finset ℤ), ‖H j.natAbs R/H k.natAbs t‖ ≤ K/sqrt R := by
  obtain ⟨A,hA,m⟩ := h.far_neighbors ht ht' hc low
  obtain ⟨B,hB,up⟩ := h.far_factorial
  let K := max A (B/‖H 0 t‖)
  refine ⟨K,hA.trans (le_max_left ..),?_⟩
  intro R hR k j hj
  have sa := sqrt_nonneg R
  by_cases h0 : k=0
  · subst k
    have ho : j.natAbs ≤ 1 := by simp only [Finset.mem_insert,Finset.mem_singleton] at hj; rcases hj with rfl|rfl|rfl <;> decide
    have lo : ‖H j.natAbs R‖ ≤ B/sqrt R := by
      have e := up R hR j.natAbs
      interval_cases j.natAbs <;> norm_num at e ⊢
      · exact e
      · nlinarith only [e,div_nonneg hB sa]
    rw [norm_div]
    change ‖H j.natAbs R‖/‖H 0 t‖ ≤ _
    calc
      _ ≤ (B/sqrt R)/‖H 0 t‖ := div_le_div_of_nonneg_right lo (norm_nonneg _)
      _ = (B/‖H 0 t‖)/sqrt R := by ring
      _ ≤ _ := div_le_div_of_nonneg_right (le_max_right ..) sa
  · let n := k.natAbs-1
    have nk : n+1=k.natAbs := by dsimp [n]; omega
    have j₀ : n ≤ j.natAbs ∧ j.natAbs ≤ n+2 := by
      simp only [Finset.mem_insert,Finset.mem_singleton] at hj
      rcases hj with rfl|rfl|rfl <;> dsimp [n] <;> omega
    have jm : n + (j.natAbs - n) = j.natAbs := by omega
    have e := m R hR n (j.natAbs-n) (by omega)
    rw [jm,nk] at e
    exact e.trans (div_le_div_of_nonneg_right (le_max_left ..) sa)

theorem HankelOutgoing.angularField_far_bound {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    {t : ℝ} (ht : 0 < t) (ht' : t ≤ 1) {δ : ℝ} (hδ : 0 < δ)
    (low : ∀ n : ℕ, δ*(n.factorial:ℝ)/t^(n+1) ≤ ‖H (n+1) t‖) :
    ∃ K ≥ 0, ∀ (c : ℤ → ℂ), Summable c → ∀ y x : ℂ, 32 ≤ dist x y →
      ‖angularField H t c y x‖ ≤ K/sqrt (dist x y) * ∑' k, ‖c k‖ := by
  obtain ⟨K,hK,b⟩ := h.far_order_bound ht ht' hδ low
  refine ⟨K,hK,?_⟩
  intro c hc y x hx
  have s := hc.norm.hasSum.mul_left (K/sqrt (dist x y))
  apply tsum_of_norm_bounded s
  intro k
  rw [norm_angularTerm _ _ _ _ _ (dist_pos.mp (by linarith only [hx])),mul_comm ‖c k‖]
  exact mul_le_mul_of_nonneg_right (b _ hx k k (by simp)) (norm_nonneg _)

theorem angularTerm_eq_fourier (H : ℕ → ℂ → ℂ) (t : ℝ) (c : ℤ → ℂ) {y x : ℂ} (hx : x ≠ y) (k : ℤ) :
    angularTerm H t c y k x =
      (c k*fourier k ((x-y).arg:Angle)) * (H k.natAbs (dist x y)/H k.natAbs t) := by
  let z := x-y
  have hn : z ≠ 0 := sub_ne_zero.mpr hx
  cases k with
  | ofNat j =>
    change (c j/H j t)*cylindrical H j z = (c j*fourier (j:ℤ) (z.arg:Angle))*(H j ‖z‖/H j t)
    rw [angularUnit_fourier hn,cylindrical_eq_phase]
    ring
  | negSucc j =>
    have phase := angularUnit_fourier hn (j+1)
    have conjq : angularUnit (conj z) = conj (angularUnit z) := by simp [angularUnit]
    change (c _/((-1:ℂ)^(j+1)*H (j+1) t))*((-1:ℂ)^(j+1)*cylindrical H (j+1) (conj z)) =
      (c _*fourier (-((j+1:ℕ):ℤ)) (z.arg:Angle))*(H (j+1) ‖z‖/H (j+1) t)
    rw [fourier_neg,phase,map_pow,cylindrical_eq_phase,conjq,Complex.norm_conj]
    have ne : (-1:ℂ)^(j+1) ≠ 0 := pow_ne_zero _ (by norm_num)
    by_cases h0 : H (j+1) t=0
    · simp [h0]
    · field_simp

/-- The physical disk scatter is precisely the negative outgoing field
with coefficients given by the Fourier readout of its incoming wall data. -/
theorem HankelAnalytic.diskScatter_eq_neg_angularField {H : ℕ → ℂ → ℂ} (h : HankelAnalytic H)
    (g : C(Angle,ℂ)) (d : Disk) (ht : 0 < d.radius) (hs : Summable (fourierCoeff g))
    {x : ℂ} (hx : d.radius ≤ dist x d.center) :
    diskScatter (fun n (r:ℝ) => H n r) g d x = -angularField H d.radius (fourierCoeff g) d.center x := by
  let c := fourierCoeff g
  let f (k : ℤ) := angularTerm H d.radius c d.center k x
  let θ : Angle := (x-d.center).arg
  let R := dist x d.center
  have ne : x ≠ d.center := dist_pos.mp (ht.trans_le hx)
  have summ : Summable f := h.summable_field ht hs hx
  have pos : Summable (fun n : ℕ => f (n:ℤ)) := summ.comp_injective Nat.cast_injective
  have plus := (summable_nat_add_iff 1).mpr pos
  have minus : Summable (fun n : ℕ => f (-((n:ℤ)+1))) :=
    summ.comp_injective (fun i j (eq : -((i:ℤ)+1) = -((j:ℤ)+1)) => by omega)
  have val (k : ℤ) : f k = (c k*fourier k θ)*(H k.natAbs R/H k.natAbs d.radius) :=
    angularTerm_eq_fourier _ _ _ ne k
  have z : f 0 = c 0*(H 0 R/H 0 d.radius) := by rw [val,fourier_zero,mul_one]; rfl
  have part (n : ℕ) : pairTerm (fun j (s:ℝ) => H j s) g d.radius R θ n =
      -(f ((n:ℤ)+1)+f (-((n:ℤ)+1))) := by
    rw [val,val]
    change -(_+_)*(_/_) = -(_*(_/_) + _*(_/_))
    simp only [Int.natAbs_neg,show ((n:ℤ)+1).natAbs=n+1 by omega]
    dsimp only [c]
    ring
  change -c 0*(H 0 R/H 0 d.radius) + (∑' n, pairTerm _ g d.radius R θ n) = -(∑' k, f k)
  rw [tsum_of_nat_of_neg_add_one pos minus,pos.tsum_eq_zero_add]
  push_cast at plus ⊢
  simp_rw [part]
  rw [tsum_neg,plus.tsum_add minus,z]
  ring

end
end OneWave.DiskGeometry
