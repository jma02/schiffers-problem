import OneWaveOneDisk

/-! # Selecting the positive-radius physical stages for a one-disk conclusion -/

open Set Metric Filter Topology Schiffer
open scoped Classical
noncomputable section
namespace OneWave.Many.AccessPlan
open Wave

variable {Ω O Y : Set ℂ} {u : ℂ → ℂ} {a d : ℂ} {R ε : ℝ}
  (A : AccessPlan Ω O u a R ε) {V : ℂ → ℂ → ℂ}

/-- For this center the entire field branch has the required first variation.
At each sufficiently small positive parameter the wave and top material may be
chosen afresh, with the indicated consequence of an empty top chamber set. -/
def StageWitness (y : ℂ) (variation : ℂ → ℂ) (Q : ℝ → Prop) : Prop :=
  ∃ v : ℝ → ℂ → ℂ, ContinuousOn variation A.K ∧
    TendstoUniformlyOn (fun t x => t⁻¹ • (v t x - u x)) variation (𝓝[>] 0) A.K ∧
    ∃ ρ > 0, R+ρ < dist (0:ℂ) y ∧ ∀ᶠ t in 𝓝[>] 0,
      ∃ (p : Wave ℂ) (T : Set ℂ), DiskStage Ω A.K A.paths a y R ρ ε p T (v t) ∧
        (boundedChambers (closure T) (v t) = ∅ → Q t)

/-- Local physical witnesses yield the target property at every sufficiently small
positive parameter, for an open dense set of source centers. -/
theorem open_dense_of_stages {Q : ℂ → ℝ → Prop}
    (hu : AnalyticOnNhd ℝ u Ω) (inc : O ⊆ Ω) (op : IsOpen O) (conn : IsPreconnected O)
    (punct : ∀ z ∈ O, IsPreconnected (O \ {z}))
    (ray : ∀ᶠ t : ℝ in atTop, t • d ∈ O)
    (far : Tendsto (fun t : ℝ => u (t • d) - Complex.exp (t * Complex.I)) atTop (𝓝 0))
    (hR : 0 < R) (he : 0 < ε)
    (openY : IsOpen Y) (connectedY : IsConnected Y) (subY : Y ⊆ O) (dis : Disjoint Y A.K)
    (pole : ∀ e ∈ A.paths, ∀ x ∈ segment ℝ e.1 e.2, u x = 0 → DiskResponseAt O u V x)
    (stages : ∀ y ∈ Y, A.StageWitness y (V y) (Q y)) :
    ∃ G : Set Y, IsOpen G ∧ Dense G ∧ G.Nonempty ∧ ∀ y ∈ G, ∀ᶠ t in 𝓝[>] 0, Q y t := by
  classical
  letI : Nonempty (Wave ℂ) := ⟨⟨1,zero_lt_one,1,norm_one,0⟩⟩
  unfold StageWitness at stages
  choose! v data using stages
  choose! ρ pos sep physical using fun y hy => (data y hy).2.2
  let good (y : ℂ) (t : ℝ) (c : Wave ℂ × Set ℂ) :=
    DiskStage Ω A.K A.paths a y R (ρ y) ε c.1 c.2 (v y t) ∧
      (boundedChambers (closure c.2) (v y t) = ∅ → Q y t)
  let selected (y : ℂ) (t : ℝ) := Classical.epsilon (good y t)
  have chosen (y : ℂ) (hy : y ∈ Y) : ∀ᶠ t in 𝓝[>] 0, good y t (selected y t) := by
    filter_upwards [physical y hy] with t ht
    obtain ⟨p,T,fit,finish⟩ := ht
    exact Classical.epsilon_spec ⟨(p,T),fit,finish⟩
  have family : DiskFamily A Y (fun y t => (selected y t).1) (fun y t => (selected y t).2) v V :=
    ⟨openY,connectedY,subY,dis,fun y hy => (data y hy).1,fun y hy => (data y hy).2.1,pole,
      fun y hy => ⟨ρ y,pos y hy,sep y hy,(chosen y hy).mono fun _ ht => ht.1⟩⟩
  obtain ⟨G,ho,hd,hn,greatest⟩ := family.open_dense_greatest hu inc op conn punct ray far hR he
  refine ⟨G,ho,hd,hn,fun y hy => ?_⟩
  filter_upwards [chosen y y.property,greatest y hy] with t hs ht
  exact hs.2 ht.1

/-- A parameter-independent conclusion needs just one successful positive-radius
experiment from the open dense family. -/
theorem conclusion_of_stages {P : Prop}
    (hu : AnalyticOnNhd ℝ u Ω) (inc : O ⊆ Ω) (op : IsOpen O) (conn : IsPreconnected O)
    (punct : ∀ z ∈ O, IsPreconnected (O \ {z}))
    (ray : ∀ᶠ t : ℝ in atTop, t • d ∈ O)
    (far : Tendsto (fun t : ℝ => u (t • d) - Complex.exp (t * Complex.I)) atTop (𝓝 0))
    (hR : 0 < R) (he : 0 < ε)
    (openY : IsOpen Y) (connectedY : IsConnected Y) (subY : Y ⊆ O) (dis : Disjoint Y A.K)
    (pole : ∀ e ∈ A.paths, ∀ x ∈ segment ℝ e.1 e.2, u x = 0 → DiskResponseAt O u V x)
    (stages : ∀ y ∈ Y, A.StageWitness y (V y) (fun _ => P)) : P := by
  obtain ⟨G,_,_,⟨y,hy⟩,result⟩ := A.open_dense_of_stages (Q := fun _ _ => P) hu inc op conn
    punct ray far hR he openY connectedY subY dis pole stages
  obtain ⟨_,hp⟩ := (result y hy).exists
  exact hp

end OneWave.Many.AccessPlan
