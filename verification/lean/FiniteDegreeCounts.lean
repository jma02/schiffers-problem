import FiniteTwoComponents

/-!
# A degree-sensitive two-component certificate

At a crossing, the same new pairs are bounded by the chamber charge and
by the degree cap. The two counters in the certificate distinguish the
part of the connected count accumulated on each side of that cap.
-/

namespace Schiffer.TwoComponents

/-- The crossing recurrence with a common upper bound on degrees. -/
inductive CappedCounts (D : ℕ) : ℕ → ℕ → ℕ → Prop
  | terminal {h x y t : ℕ} (hx : x ≤ t) (ht : t ≤ h + 1)
      (hy : y + t*t ≤ t*(h+2)) : CappedCounts D h x y
  | crossing {h x y n a b t : ℕ} (ht : 2 ≤ t) (cost : n + 2*t = h + 1)
      (child : CappedCounts D n a b) (hx : x ≤ a+t)
      (hy : y + t*t ≤ b + t*(h+1)) (hyD : y ≤ b+t*D) : CappedCounts D h x y
  | smooth {n a b x y t : ℕ} (hn : 2 ≤ n) (child : CappedCounts D n a b)
      (hx : x ≤ a+1) (hy : y ≤ b+1+t*(a+1)) : CappedCounts D (n+1+t) x y

private def highPenalty (a h D : ℕ) := 3*a - 2*min h D - 5

private theorem terminal_budget {h y t u v : ℕ}
    (hy : y+t*t ≤ t*(h+2)) (huv : u+v ≤ t-3) :
    4*y+3*t^2+u^2+v^2 ≤ 9+(4*h+2)*t := by
  by_cases ht : 3 ≤ t
  · have hsq := Nat.pow_le_pow_left huv 2
    have ht' : t-3+3=t := by omega
    zify [ht] at hsq hy ⊢
    nlinarith
  · have hu : u=0 := by omega
    have hv : v=0 := by omega
    subst u v
    zify at hy ⊢
    nlinarith [sq_nonneg ((t:ℤ)-3)]

/-- Charge for the crossing using its chamber cost. -/
private theorem crossing_budget {h n b y t m : ℕ} (ht : 2 ≤ t)
    (cost : n+2*t=h+1) (hy : y+t*t ≤ b+t*(h+1)) :
    4*y+3*(m+t)^2+(4*n+2)*m+(t-2)*(t+2*m)
      ≤ 4*b+3*m^2+(4*h+2)*(m+t) := by
  have hcost := congrArg (fun z : ℕ => z*m) cost
  zify [ht] at hy hcost ⊢
  nlinarith

/-- Above the degree cap the same crossing supplies an extra charge. -/
private theorem crossing_degree_budget {D h n b y t m : ℕ} (ht : 2 ≤ t)
    (hn : D ≤ n) (cost : n+2*t=h+1) (hy : y ≤ b+t*D) :
    4*y+3*(m+t)^2+(4*n+2)*m+(t-2)*(t+2*m)+4*t*(n-D+t)
      ≤ 4*b+3*m^2+(4*h+2)*(m+t) := by
  have hcost := congrArg (fun z : ℕ => z*m) cost
  have hcost' := congrArg (fun z : ℕ => z*t) cost
  zify [ht, hn] at hy hcost hcost' ⊢
  nlinarith

private theorem smooth_budget {n b c y t m : ℕ} (hn : 2 ≤ n)
    (hm : m ≤ n+1) (hc : c ≤ m) (hy : y ≤ b+1+t*(c+1)) :
    4*y+3*(m+1)^2+(4*n+2)*m+(2*(n-2)+1)
      ≤ 4*b+3*m^2+(4*(n+1+t)+2)*(m+1) := by
  have hmul := Nat.mul_le_mul_left t hc
  zify [hn] at hmul hm hy ⊢
  nlinarith

/-- A unit increase of a penalty below the chamber threshold. -/
private theorem square_step {u v n : ℕ} (hu : u ≤ n-2) (hv : v ≤ u+1) :
    v^2 ≤ u^2+2*(n-2)+1 := by
  nlinarith [Nat.pow_le_pow_left hv 2]

/-- At and above the threshold, the cap pays for the low counter. -/
private theorem low_step {D n l t : ℕ} (hl : l ≤ n-D) :
    (l+t-3)^2 ≤ (l-3)^2 + 4*t*(n-D+t) := by
  have hs : l+t-3 ≤ (l-3)+t := by omega
  have ht := Nat.mul_le_mul_left t (show l-3 ≤ n-D by omega)
  nlinarith [Nat.pow_le_pow_left hs 2]

theorem CappedCounts.certificate {D h x y : ℕ} (c : CappedCounts D h x y) :
    ∃ a l : ℕ, x ≤ a+l ∧ a+l ≤ h+1 ∧ l ≤ h-D ∧
      4*y+3*(a+l)^2+(3*a-2*min h D-5)^2+(l-3)^2 ≤ 9+(4*h+2)*(a+l) := by
  induction c with
  | @terminal h x y t hx ht hy =>
    let a := min t (D+1)
    let l := t-a
    have he : a+l=t := by dsimp [l,a]; omega
    refine ⟨a,l,by omega,by omega,by dsimp [l,a]; omega,?_⟩
    rw [he]
    apply terminal_budget hy
    dsimp [a,l]
    omega
  | @crossing h x y n c b t ht cost _ hx hy hyD ih =>
    obtain ⟨a,l,hc,hm,hl,hold⟩ := ih
    let s := min t (2*(min h D - min n D)/3)
    let r := t-s
    have hsum : (a+s)+(l+r)=(a+l)+t := by dsimp [s,r]; omega
    have hcount : l+r ≤ h-D := by dsimp [s,r]; omega
    have hpen : highPenalty (a+s) h D ≤ highPenalty a n D := by
      dsimp [highPenalty,s]
      omega
    have hsq := Nat.pow_le_pow_left hpen 2
    change (highPenalty (a+s) h D)^2 ≤ (highPenalty a n D)^2 at hsq
    change 4*b+3*(a+l)^2+(highPenalty a n D)^2+(l-3)^2 ≤ _ at hold
    refine ⟨a+s,l+r,by omega,by omega,hcount,?_⟩
    change 4*y+3*((a+s)+(l+r))^2+(highPenalty (a+s) h D)^2+(l+r-3)^2 ≤ _
    rw [hsum]
    by_cases hn : D ≤ n
    · have hr : r=t := by dsimp [r,s]; omega
      rw [hr]
      have hlo := low_step (t := t) hl
      have hb := crossing_degree_budget (m := a+l) ht hn cost hyD
      omega
    · have hl0 : l=0 := by omega
      have hr : l+r-3 ≤ t-2 := by dsimp [r]; omega
      have hs' : (l+r-3)^2 ≤ (t-2)*(t+2*(a+l)) := by
        calc
          (l+r-3)^2 ≤ (t-2)^2 := Nat.pow_le_pow_left hr 2
          _ ≤ (t-2)*(t+2*(a+l)) := by
            rw [pow_two]
            exact Nat.mul_le_mul_left _ (by omega)
      have hb := crossing_budget (m := a+l) ht cost hy
      omega
  | @smooth n c b x y t hn _ hx hy ih =>
    obtain ⟨a,l,hc,hm,hl,hold⟩ := ih
    have hb := smooth_budget hn hm hc hy
    change 4*b+3*(a+l)^2+(highPenalty a n D)^2+(l-3)^2 ≤ _ at hold
    by_cases hd : n+1+t ≤ D
    · refine ⟨a+1,l,by omega,by omega,by omega,?_⟩
      have he : a+1+l=(a+l)+1 := by omega
      have hu : highPenalty a n D ≤ n-2 := by dsimp [highPenalty]; omega
      have hv : highPenalty (a+1) (n+1+t) D ≤ highPenalty a n D+1 := by
        dsimp [highPenalty]; omega
      have hs := square_step hu hv
      change 4*y+3*(a+1+l)^2+(highPenalty (a+1) (n+1+t) D)^2+(l-3)^2 ≤ _
      rw [he]
      omega
    · refine ⟨a,l+1,by omega,by omega,by omega,?_⟩
      have he : a+(l+1)=(a+l)+1 := by omega
      have hu : l-3 ≤ n-2 := by omega
      have hv : l+1-3 ≤ (l-3)+1 := by omega
      have hs := square_step hu hv
      have hp : highPenalty a (n+1+t) D ≤ highPenalty a n D := by
        dsimp [highPenalty]; omega
      have hs' := Nat.pow_le_pow_left hp 2
      change 4*y+3*(a+(l+1))^2+(highPenalty a (n+1+t) D)^2+(l+1-3)^2 ≤ _
      rw [he]
      omega

/-- Weighted Cauchy inequality for the three deviations in the certificate. -/
private theorem deviations_cauchy (u v w : ℤ) :
    3*(u+v+3*w)^2 ≤ 13*(u^2+3*v^2+3*w^2) := by
  nlinarith only [sq_nonneg (u-3*v), sq_nonneg (u-w), sq_nonneg (3*v-w)]

/-- Eliminating the two counters gives an explicit penalty for a degree deficit. -/
theorem CappedCounts.degree_deficit {D h x y : ℕ} (c : CappedCounts D h x y) :
    156*y+3*(2*(h-D)-13)^2 ≤ 52*(h^2+h+7) := by
  obtain ⟨a,l,_,_,_,hc⟩ := c.certificate
  let v := 3*a-2*min h D-5
  let w := l-3
  let z := 2*(h-D)-13
  change 4*y+3*(a+l)^2+v^2+w^2 ≤ _ at hc
  change 156*y+3*z^2 ≤ _
  have hz : z=0 ∨ z+3*(a+l) ≤ 2*h+1+v+3*w := by dsimp [z,v,w]; omega
  zify at hc hz ⊢
  let u := 2*(h:ℤ)+1-3*(a+l)
  have henergy : 12*(y:ℤ)+(u^2+3*(v:ℤ)^2+3*(w:ℤ)^2) ≤ 4*(h^2+h+7) := by
    dsimp [u]
    nlinarith only [hc]
  rcases hz with hzero | hpos
  · rw [hzero]
    nlinarith only [henergy, sq_nonneg u, sq_nonneg (v:ℤ), sq_nonneg (w:ℤ)]
  · have hle : (z:ℤ) ≤ u+v+3*w := by dsimp [u]; omega
    have hs := mul_self_le_mul_self (show (0:ℤ) ≤ z by positivity) hle
    nlinarith only [henergy, deviations_cauchy u v w, hs]

/-- Combining the degree deficit with the graph bound removes the degree parameter. -/
theorem CappedCounts.graph_bound {D h x y : ℕ} (c : CappedCounts D h x y)
    (hgraph : y+(h+2)*D ≤ (h+2)^2) :
    156*(h+2)^2*y+3*(2*y-17*(h+2))^2 ≤ 52*(h+2)^2*(h^2+h+7) := by
  let z := 2*(h-D)-13
  have hz : 2*(h+2) ≤ 17+2*D+z := by dsimp [z]; omega
  have hmul := Nat.mul_le_mul_left (h+2) hz
  have hline : 2*y ≤ 17*(h+2)+(h+2)*z := by nlinarith only [hgraph,hmul]
  have hs := Nat.pow_le_pow_left (show 2*y-17*(h+2) ≤ (h+2)*z by omega) 2
  have hd : 156*y+3*z^2 ≤ 52*(h^2+h+7) := c.degree_deficit
  have hbound := Nat.mul_le_mul_left ((h+2)^2) hd
  nlinarith only [hs,hbound]

end Schiffer.TwoComponents
