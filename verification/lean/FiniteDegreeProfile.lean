import FiniteDegreeGraph
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Zify

/-!
# Counting physical partners before a crossing

The graph counts a connected candidate by an edge to one auxiliary vertex.
A comparison at local chamber budget h can have w distinct, already available
outside partners for each connected choice. Put T = h+w+2. The weight of the
comparison counts the ordinary list and those additional edges. After a
crossing an owner can contribute at most the maximum degree D even to the
weighted count.

The operations below are numerical hypotheses. In the application the
geometric justification of the operations and of the graph properties is
given in the companion paper.
-/

namespace Schiffer.DegreeGraph

/-- The weighted count is at most a terminal product, or at most the
weighted free count and the contributions of the t owner groups. -/
inductive Budget (D : ℕ) : ℕ → ℕ → ℕ → Prop
  | terminal {w T y t : ℕ} (room : w+t < T) (upper : y ≤ t*(T-t)) : Budget D w T y
  | crossing {w T n y b t : ℕ} (ht : 2 ≤ t) (cost : n+2*t = T+1)
      (child : Budget D w n b)
      (upper : y ≤ b+t*min D (T-t-1)) : Budget D w T y

variable {D w T n y b t : ℕ}

theorem Budget.room (p : Budget D w T y) : w < T := by
  induction p with
  | terminal => omega
  | crossing => omega

/-- Adding back the full required carrier costs one unit and creates the
carrier alone together with its w external partnerships. The external
counter may then be reduced, keeping T unchanged. -/
theorem Budget.smooth {w' : ℕ} (p : Budget D w T y) (hw : w' ≤ w)
    (hb : b ≤ y+w+1) : Budget D w' (T+1) b := by
  induction p generalizing b with
  | @terminal T y t hr hu =>
    refine .terminal (t:=t+1) (by omega) ?_
    rw [show T+1-(t+1)=T-t by omega, Nat.add_mul, Nat.one_mul]
    omega
  | @crossing T n y r t ht he _ hu ih =>
    refine .crossing (n:=n+1) (b:=r+w+1) ht (by omega) (ih le_rfl) ?_
    have hmon := Nat.mul_le_mul_left t
      (show min D (T-t-1) ≤ min D (T+1-t-1) by omega)
    omega

private theorem degree_step (ht : 2 ≤ t) (he : n+2*t=T+1) (D : ℕ) :
    n^2 + 3*t*min D (T-t-1) + (T-D)^2 ≤ T^2 + (n-D)^2 := by
  let z := min D (T-t-1)
  have hz : z ≤ D ∧ z ≤ n+(t-2) := by dsimp [z]; omega
  have gap : (T-D)^2 + (n-z)^2 ≤ (T-z)^2 + (n-D)^2 := by
    have a : (T-D)-(n-D) ≤ (T-z)-(n-z) := by omega
    have b : (T-D)+(n-D) ≤ (T-z)+(n-z) := by omega
    have prod := Nat.mul_le_mul a b
    have a₀ : n-D ≤ T-D := by omega
    have a₁ : n-z ≤ T-z := by omega
    zify [a₀,a₁] at prod ⊢
    nlinarith only [prod]
  have aux : n^2 + 3*t*z + (T-z)^2 ≤ T^2 + (n-z)^2 := by
    have hzT : z ≤ T := by omega
    have htz := congrArg (fun k => k*z) he
    have hf := Nat.mul_le_mul (show z-n ≤ t-2 by omega) (show z-n ≤ z by omega)
    rcases le_total n z with hn | hn
    · rw [Nat.sub_eq_zero_of_le hn]
      zify [ht,hn,hzT] at hf htz ⊢
      nlinarith only [htz,hf]
    · have hpos := Nat.mul_le_mul_right z ht
      zify [hn,hzT] at hpos htz ⊢
      nlinarith only [htz,hpos]
  change n^2 + 3*t*z + _ ≤ _
  omega

/-- Either the terminal product suffices or the degree cap gives a
quadratic saving from the usual crossing estimate. -/
theorem Budget.dichotomy (p : Budget D w T y) :
    4*y ≤ T^2 ∨ 3*y + (T-D)^2 ≤ T^2 := by
  induction p with
  | @terminal T y t hr hu =>
    left
    have ht : t ≤ T := by omega
    zify [ht] at hu ⊢
    nlinarith only [hu, sq_nonneg ((T:ℤ)-2*t)]
  | @crossing T n y b t ht cost _ hu ih =>
    have step (hh : 3*b+(n-D)^2 ≤ n^2) : 3*y+(T-D)^2 ≤ T^2 := by
      have inc := degree_step ht cost D
      nlinarith only [inc,hu,hh]
    rcases ih with h | h
    · by_cases small : n ≤ 2*D
      · right
        apply step
        have sq := Nat.pow_le_pow_left (show 2*(n-D) ≤ n by omega) 2
        nlinarith only [h,sq]
      · left
        have hm := Nat.mul_le_mul_left t (min_le_left D (T-t-1))
        have hT : n+t ≤ T := by omega
        have he := Nat.pow_le_pow_left hT 2
        have hd := Nat.mul_le_mul_left t (show 2*D ≤ n by omega)
        nlinarith only [hm,hd,he,h,hu,Nat.zero_le (t^2)]
    · exact Or.inr (step h)

/-- Parameter-free polynomial inequality for the size of the edge family. -/
theorem Budget.quadratic (p : Budget D w T y) (graph : y ≤ T*(T-D)) :
    y^2+3*T^2*y ≤ T^4 := by
  rcases p.dichotomy with hl | hr
  · have sq := Nat.pow_le_pow_left hl 2
    have lin := Nat.mul_le_mul_left (T^2) hl
    nlinarith only [lin,sq,Nat.zero_le (T^4)]
  · have sq := Nat.pow_le_pow_left graph 2
    have lin := Nat.mul_le_mul_left (T^2) hr
    nlinarith only [sq,lin]

/-- The graph conditions and the weighted chamber comparison together
give leading coefficient (√13−3)/2. -/
theorem graph_profile_bound {α : Type*} [DecidableEq α] {E : Finset (Finset α)} {h : ℕ}
    (two : ∀ e ∈ E, e.card = 2) (tri : TriangleFree E)
    (avoid : HasAvoidingCovers E h) (count : Budget (maxDegree E) 0 (h+2) E.card) :
    E.card^2+3*(h+2)^2*E.card ≤ (h+2)^4 :=
  count.quadratic (edge_count_bound two tri avoid).2

end Schiffer.DegreeGraph
