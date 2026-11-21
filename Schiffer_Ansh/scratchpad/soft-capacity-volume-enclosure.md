# A one-wave capacity bound for arbitrary three-dimensional sound-soft solids

Let K be any bounded admissible C² sound-soft obstacle with connected exterior in three dimensions. The electrical capacitary radius is κ=k cap(K)/(4π), with cap(B_R)=4πR. For every positive k and every prescribed direction, **κ≤0.3268 suffices for uniqueness against every admissible soft rival**. The true solid can have arbitrarily large diameter or arbitrarily many components. A more precise real-variable test follows below. The old sufficient cutoff was log(6/5)≈0.18232.

## Experiment 1. Convert an exterior field envelope into a capacity bound for all candidates

Write μ for the Newton equilibrium charge on K, p=N∗μ, N(x)=1/(4π|x|), so cap(K)=μ(K) and p=1 on K. For 0<t<1 the compact level solid L_t={p≥t} contains K, and its complement is connected: a bounded component of {p<t} would have a harmonic interior minimum. Its capacity is at most cap(K)/t. Indeed μ/t has potential at least one on L_t; integrate that potential against the equilibrium measure of L_t and reverse the integrals, using that the latter conductor's potential is everywhere ≤1.

Let Q=2^(1/3)π. If every matching rival is confined to L_t and κ/t<Q, the sharp three-dimensional isocapacitary inequality bounds its filled enclosure's volume:

    |L_t| ≤ (4π/3) [cap(L_t)/(4π)]³ < 2 (4π/3) (π/k)³.

Two distinct soft candidates in L_t have a bounded connected discrepancy contained in L_t, because its complement is connected to infinity. The real and imaginary parts of the total field on that discrepancy are independent Dirichlet eigenfunctions at k². The first eigenvalue is simple and lower. A sign-changing eigenfunction then gives two disjoint sign sets, each of volume at least (4π/3)(π/k)³ by Faber–Krahn. Truncation supplies the Dirichlet energy spaces even at irregular intersections. [Discrepancy proof](phase.md)

**What worked.** Bounding the volume by capacity uses the spectral cost of two nodal domains. It replaces the earlier estimate of the first eigenvalue via a supremum of the Newton potential of occupied volume. **Limit.** A volume bound without confinement of the entire discrepancy cannot exclude a rival.

## Experiment 2. Keep the equilibrium potential at its actual value before using Jensen

Choose m=sk, s>0, let a=1/s², put Y_m(x)=exp(−m|x|)N(x), b=(N−Y_m)∗μ and H=sup b. The previously proved Yukawa comparison gives the true scattered field w the bound

    |w(x)| ≤ [p(x)+a b(x)]/[1−(2+a)H]       if (2+a)H<1.

It follows from the maximum principle for the Yukawa Dirichlet lift, the absolutely convergent resolvent difference, and inversion of its boundary trace. The denominator condition also guarantees the inversion used there. [Proof, Experiment 3](soft-yukawa-comparison.md)

At a point where p(x)=p>0, apply Jensen's inequality to u↦u(1−exp(−m/u)) against the normalized finite measure μ/cap(K), with u=1/|x−y|. This increasing concave function has continuous value zero at u=0. Its mean argument is 4πp/cap(K). Hence

    b(x) ≤ p [1−exp(−sκ/p)],           H ≤ 1−exp(−sκ).

Both the bound for b and the resulting bound on p+a b are increasing functions of p. Define

    B_s(κ)=(2+s⁻²)[1−exp(−sκ)] + (κ/Q)[1+s⁻²(1−exp(−sQ))].

If 0<κ<Q and B_s(κ)<1, then at t₀=κ/Q the field bound just proved gives a uniform upper bound strictly below one for |w| throughout {p<t₀}. By continuity of the bound in t one may increase t slightly, still below one, and retain the same strict conclusion on {p<t}. The total field there cannot vanish. From infinity, follow any path in the connected sublevel to a proposed rival. At first contact its zero trace would contradict the true field's nonvanishing. All rivals therefore lie in L_t, with κ/t<Q as required in Experiment 1. The case K empty would give zero scattering and is immediate by the nonzero plane wave.

For s=1 the positive root of B_1(κ)=1 is approximately 0.3268501. The stated closed cutoff 0.3268 lies strictly below it. The accompanying standard-library Python check uses exact fractions, Archimedes' lower bound 223/71 for π, and odd-degree Taylor lower bounds for the two negative exponentials. It proves a strict margin without floating-point Bessel or PDE calculations. B_s is increasing in κ, so checking the endpoint suffices. [Arithmetic check](soft_capacity_cutoff_check.py)

**What worked.** The level used for confinement has p near κ/Q, which can be much smaller than the wall value one. Evaluating Jensen there and using the capacity of the level improves the universal constant. **Limit.** This gives a sufficient bound on the true obstacle's capacity. It does not classify all higher-capacity one-wave data.
