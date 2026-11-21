# Frequency separation with an arbitrary second incident direction

Fix two distinct admissible bounded sound-soft obstacles, or two distinct admissible bounded sound-hard obstacles, in any dimension n ≥ 2. The obstacles have C² boundaries and connected exteriors. Let Φ(k,d) in L² of the observation sphere be the difference of their full complex far fields at the *same* incident direction d. Define

    m(k) = min over unit d of ||Φ(k,d)||₂.

If m(k₀)=0 at k₀>0, there are positive constants a,b,ε depending on the pair and k₀ such that

    a |k−k₀| ≤ m(k) ≤ b |k−k₀|      when |k−k₀| < ε.

Thus even allowing the second direction to depend on frequency and on the pair cannot hide the first-order difference of the two far fields. In particular the exceptional frequencies of a fixed pair are finite on every compact subinterval of (0,∞). These claims concern exact columns and a fixed pair.

## Experiment 1. Separate a frequency change from every entire incident correction

At a collision (k₀,d₀) write H=∂ₖΦ(k₀,d₀), and let T be the difference of the far-field operators at k₀ acting on any entire incident solution h of the Helmholtz equation. Then H is outside the range of T, even when h need not be a plane wave.

Suppose H+Th=0. On each physical exterior write Uᵢ for the total field at the collision, and Vᵢ for its frequency derivative plus the total field for h at k₀. The wall condition for Vᵢ is homogeneous and (Δ+k₀²)Vᵢ=−2k₀Uᵢ. On the unbounded common exterior G the difference of the Vᵢ is an outgoing homogeneous solution with zero far field. To see outgoingness, differentiate the exterior Green representation of the scattered difference on a fixed sphere. The kernel derivative multiplies the undifferentiated Cauchy-data difference, which is zero there. The entire incident corrections and incident derivatives cancel in the difference. Rellich gives V₁=V₂ in G.

In each physical exterior the divergence of the Wronskian vector field conjugate(Uᵢ)∇Vᵢ−Vᵢ∇conjugate(Uᵢ) equals −2k₀|Uᵢ|². The normal flux vanishes on its own wall. Integrate in the full physical exterior and subtract the integral in G, with a common exterior cutoff. Integration in G is justified by cutting off within distance δ of the two walls. The layer has volume O(δ) and at almost every point its closest-wall normal pairs with the common flux to give o(1), by continuity up to that particular wall. The gradient of the cutoff costs only O(1/δ). The difference yields zero integral of |Uᵢ|² on each bounded discrepancy. At least one such discrepancy has interior for distinct regular solids. Physical unique continuation contradicts the prescribed incident wave. [Detailed wall cutoff](stress.md)

**What worked.** Adding an entire incident solution at the fixed frequency changes no volume source in the differentiated equation. **Limit.** An arbitrary limit of such corrections need not be the image of a single entire incident field. A closed-range claim would need a further argument.

## Experiment 2. Optimize over all angular drifts

The map (k,d)↦Φ(k,d) is real analytic locally for k>0, valued in L² on the observation sphere. At fixed positive frequency this follows directly from the plane-wave trace on a fixed enclosing sphere or on the physical boundary. The fixed-domain outgoing variational operator and the boundary map on the enclosing sphere vary analytically with k near k₀ and are invertible there. Hence s(k,d)=||Φ(k,d)||₂² is a real analytic *scalar* in real coordinates, also when n=2. Compactness of the incident sphere gives the minimum.

If the lower estimate failed, there would be kⱼ≠k₀ approaching k₀ and dⱼ→d₀ with s(kⱼ,dⱼ)/(kⱼ−k₀)²→0. Continuity gives Φ(k₀,d₀)=0. In a real analytic chart for the unit sphere, apply the real analytic curve selection lemma to the finite-dimensional semianalytic set

    k ≠ k₀,   b > 0,   s(k,d) < b(k−k₀)²

at (k₀,d₀,0). It gives real analytic k(t),d(t),b(t) through that point, satisfying the inequalities for t>0 small. Write k(t)−k₀=c tᵖ+O(tᵖ⁺¹) with c≠0. Then Φ(k(t),d(t))=o(tᵖ) in L². Its order-p Taylor coefficient therefore vanishes. [Analytic curve selection, Lemma 1.1](https://doi.org/10.1051/ro:2006022)

In that coefficient the frequency change contributes exactly cH. All angular contributions at k₀ come by linearity from the single entire incident field hₚ equal to the order-p Taylor coefficient of exp(i k₀ d(t)·x). It solves (Δ+k₀²)hₚ=0 on all of space by differentiating the fixed-frequency incident equation. Thus the zero coefficient is cH+Thₚ, contrary to Experiment 1. The upper estimate follows by keeping any colliding direction fixed. This also proves discreteness and compact-band finiteness by continuity at any purported limit point.

**What worked.** Curve selection replaces an arbitrarily irregular sequence of directions by one analytic arc in the scalar inequality. The angular correction has finite order along that arc. A first-derivative argument alone would miss arcs for which the frequency changes only at second or higher order. **Limit.** The constants need not be uniform over different pairs of obstacles.

## Consequence for a first sound-soft measurement

The [finite-candidate theorem](finitely-many.md) gives finitely many possible generators for any first exact datum at (k₀,d₀). Apply the bounds to every pair in that finite list and take the smallest lower constant and neighborhood. For **every sufficiently small nonzero frequency shift and every second incident direction**, the second measurement separates the whole list. Its smallest pairwise separation in L² is at least a fixed positive multiple of the shift's magnitude. This is also a noise margin for selecting from an exact first-data list if the second measurement error is less than half that separation. Whether the first datum alone always distinguishes the list remains the original question.
