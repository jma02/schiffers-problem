# A source certificate for one measured sound-soft far field

Work in three dimensions with the outgoing kernel exp(ik|x|)/(4π|x|), so the far-field coefficient multiplies exp(ikr)/r. The test below uses only the measured complex column F at the prescribed frequency and trial sources. It does not require an initial enclosure for an obstacle.

## Experiment 1. Confine every possible generator

Suppose a compactly supported complex measure μ reproduces the data, meaning 4πF(ω)=∫exp(−ikω·y)dμ(y) in all observation directions. Choose a compact S containing its support and a positive finite measure ν on S with |μ|≤ν. Suppose P=N∗ν≥1 everywhere on S for N(x)=1/(4π|x|). The potential may be infinite at atoms. Let M=ν(S) and E={P≥1}.

All soft obstacles producing F lie in E. The open sublevel {P<1} misses S, and P is harmonic there. It has no bounded component: on the boundary off S the potential is continuous, and at S its lower semicontinuity gives lower boundary limit at least one. The entire exterior of a large ball lies in the sublevel. Thus a path in this connected open set reaches infinity from any sublevel point. Along the path the trial outgoing potential has modulus at most P<1. For any candidate with these data the physical field agrees with the trial field outside a large ball. A first contact along this path would force the nonzero trial total field to vanish. The sublevel consequently lies in the unbounded common exterior of any two candidates.

As in the [capacity-volume proof](soft-capacity-volume-enclosure.md), integrating P against the equilibrium charge of E gives cap(E)≤M. Thus **kM/(4π)≤2^(1/3)π certifies at most one soft generator**. At equality, a connected discrepancy would have exactly twice the ground-state ball volume. Equality in Faber–Krahn would force the positive and negative sign domains to be two balls with disjoint interiors. Their closures cannot cover a connected open set containing points of both interiors and having only their combined volume. Equivalently, use the strict discrepancy inequality in [the sign-set proof](phase.md).

More generally every connected discrepancy belongs to one component of int(E). One may test each such component individually by volume, by its third Dirichlet eigenvalue, or by containing it in a slab of width less than π/k. The components may be far apart. Distinct trial certificates can also be intersected: each accessible sublevel lies in the same unbounded common exterior.

**What worked.** Nonvanishing and harmonic escape come from a computable majorant of an equivalent source. The measured coefficients need not have been emitted by that particular source. **Limit.** The condition on S is essential to this argument: a field prescribed only outside a trial source need not give the physical continuation through that source.

## Experiment 2. Build a witness from trial spheres and the measured coefficients

For one trial sphere c+R S² let ν₀ be its equilibrium measure of mass 4πR. Write a proposed complex source as dμ(c+Rθ)=g(θ)dθ, with area measure on the unit sphere. Let f_lm be the spherical harmonic coefficients of exp(ikω·c)F(ω) in an orthonormal basis. The exact coefficient equations are

    f_lm = (−i)^l j_l(kR) g_lm,

by the plane-wave expansion. They determine g whenever the corresponding Bessel factor is nonzero. At a zero the measured coefficient must vanish and that source coefficient is free. If the proposed coefficients give a smooth g and reproduce all data, set v=min on the trial sphere of N∗|μ|. Then ν=|μ|+max(1−v,0)ν₀ is admissible, with explicitly calculable mass ||g||₁+4πR max(1−v,0). For disjoint trial spheres or smooth sheets one can solve the joint linear data equations, adding positive equilibrium charges to make P≥1 on their union.

For a known physical candidate K, its outgoing single-layer charge, with the sign appropriate to the scattered field, is another possible μ. On its wall, |G_k∗μ| equals one by the boundary condition. Hence ν=|μ| already dominates to level one there. This gives the same total-variation cutoff in terms of the candidate alone, with arbitrary rivals.

**What worked.** Trial spheres make the phase, normalization and range conditions explicit. Other source surfaces are permitted by the confinement theorem. **Limit.** A finite numerical fit of harmonic coefficients is insufficient without a certified remainder. Small far-field norm alone does not imply this witness bound.
