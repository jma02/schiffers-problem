# A finite array of finite-order point multipoles cannot be a soft one-wave column

Fix odd spatial dimension \(n\ge3\), a positive frequency and any traveling incident plane wave. No nonempty sound-soft obstacle can have an exact far pattern
\[
 F(\hat x)=\sum_{j=1}^M e^{-ik a_j\cdot\hat x}P_j(\hat x)
\]
with arbitrary finitely many real centers and complex polynomials on the unit sphere. There is no restriction on their degrees. More strongly, the total field obtained by adding the incident plane wave to any such finite outgoing multipole superposition has no real hypersurface patch of zeros away from its source points.

## 1. Restrict to a two-plane that contains the incident direction

Finite derivatives of the outgoing fundamental solution produce precisely the polynomial multipliers in the displayed pattern, up to nonzero dimensional constants. In odd dimension the kernel is an exponential \(e^{ikr}\) times a finite Laurent polynomial in \(r\). Differentiating leaves an exponential times a rational function of \(x-a_j\) and \(r_j=|x-a_j|\). Combining coincident source centers, the proposed field takes the real-space form
\[
 U=e^{iks}+\sum_j Q_j(x,r_j)e^{ikr_j},\qquad s=d\cdot x.
\]
Every term after incidence decays at real infinity. The equality with any purported physical field follows by exterior continuation away from the finitely many points, since removing such points does not disconnect the physical exterior. At every wall point away from these sources \(U\) must therefore vanish.

Choose a point \(p\) of a proposed regular hypersurface patch away from the finitely many lines \(a_j+\mathbb R d\). Take an affine two-plane through \(p\) parallel to \(d\) and a tangent-transverse second direction \(e\perp d\), where transversality only requires the two-plane not to lie in the wall tangent hyperplane. Choose \(e\) so the plane avoids every center and the planar projections of distinct centers are different. For pairs with different \(d\)-coordinates this last condition is automatic; for the other pairs exclude the finitely many great subspheres \(e\cdot(a_i-a_j)=0\). Each center condition also excludes a proper subset, including when \(n=3\). The real plane has coordinates \(s,t\) and distances
\[
 r_j^2=(s-s_j)^2+(t-t_j)^2+h_j^2,\qquad h_j>0.
\]
These distinct quadratics are irreducible over \(\mathbb C[s,t]\), since their projective conics are nonsingular. Their square classes are independent in \(\mathbb C(s,t)^\times/\mathbb C(s,t)^{\times2}\), by the valuation at each irreducible factor. Thus the positive-root germs in the real plane lie in a multiquadratic function field with independent sign changes.

The restrictions of the two real phases of \(U\) vanish on a planar arc and cannot both vanish throughout the plane by real outgoing decay. Local real analytic curve decomposition therefore gives a nonsingular real analytic subarc of common zeros. Complexify it, using a one-variable holomorphic parameter. The following argument takes place in the field of meromorphic germs in that parameter.

## 2. Two algebraic equations for the exponentials force an algebraic arc

Retain those centers for which \(Q_j\) is not identically zero on the chosen plane. If no centers remain there are no zeros at all. If one such coefficient vanishes on the arc, the zero of this nonzero algebraic function lies on a proper algebraic planar curve, and the arc is already algebraic. We may therefore suppose all retained \(Q_j\) are nonzero as arc germs. Put \(f_j=ik(r_j-s)\), \(T_j=e^{f_j}\), and let \(L=\mathbb C(s,t,r_1,\ldots,r_M)\) denote the field of these restricted germs. Let \(Q^\#_j\) have conjugated coefficients on the real branch. The complexified zero identities are
\[
      1+\sum Q_j T_j=0,\qquad 1+\sum Q_j^\# T_j^{-1}=0.
\]
For one active center the product gives \(Q_1 Q_1^\#=1\). This is a proper algebraic constraint in the ambient plane since the individual multipole decays there at real infinity. The resulting arc is algebraic.

For \(M\ge2\) the two Laurent polynomials are relatively prime over \(L\). The first defines an irreducible affine hyperplane intersected with the torus. On it \(T_M=-(1+\sum_{j<M}Q_jT_j)/Q_M\). The second expression has a genuine pole along \(T_1=0\) at generic values of the remaining free coordinates, where \(T_M\ne0\). It therefore does not vanish identically on that hyperplane. Consequently the field of the \(T_j\) has transcendence degree at most \(M-2\) over \(L\), by the codimension of the ideal in the Laurent polynomial ring. Since \(\operatorname{trdeg}_{\mathbb C}L\le2\), this implies
\[
 \operatorname{trdeg}_{\mathbb C}\mathbb C(f_1,\ldots,f_M,e^{f_1},\ldots,e^{f_M})\le M.
\]
Ax's differential exponential theorem for one-variable germs says that \(\mathbb Q\)-linear independence of the \(f_j\) modulo additive constants would give transcendence degree at least \(M+1\). Thus some nonzero integer vector \(m\) gives \(\sum m_j(r_j-s)=\mathrm{constant}\) along the arc. This is a proper algebraic condition in the ambient plane: changing just the \(j\)-th square root would otherwise force \(2m_jr_j=0\) identically. Taking the field norm of the nonzero algebraic function gives a nontrivial polynomial equation for the arc after clearing denominators. This uses the proved functional transcendence theorem. [James Ax, *On Schanuel's conjectures* (1971)](https://annals.math.princeton.edu/1971/93-2/p03)

## 3. Recover an unbounded real parabola

On the algebraic curve containing an open piece of the arc, the restricted \(Q_j,f_j\) are algebraic functions of one variable. Exponentials of algebraic functions with pairwise nonconstant differences are linearly independent over algebraic functions. Indeed take a shortest relation over the function field of a common compact Riemann surface and normalize one term to one. Differentiating provides a strictly shorter relation unless each remaining coefficient \(a\) satisfies \(a'+af'=0\) for its exponent difference \(f\). The latter identity would make \(e^f\) meromorphic on the compact surface, impossible for nonconstant meromorphic \(f\), whose pole is an essential singularity after exponentiation.

Apply this independence after grouping all phases differing by constants in \(1+\sum Q_j e^{f_j}=0\). Some active \(f_j\) must be constant to cancel the incident term. Thus \(r_j-s=c\) on the real arc. Write \(b=c+s_j\); then \(b>0\) because \(h_j>0\). On this level curve
\[
 s=s_j+\frac{(t-t_j)^2+h_j^2-b^2}{2b},\qquad t\in\mathbb R .
\]
The entire real parabola misses every source since the plane does. Restricting the real analytic \(U\) to that parabola and continuing from the arc forces it to vanish all the way to infinity, contradicting \(|e^{iks}|=1\) and scattered decay. This completes the exclusion.

**What worked.** On a plane parallel to the prescribed incidence a functional transcendence estimate turns two conjugate wave equations with several distinct outgoing phases into an algebraic contact curve. An algebraic contact then forces one individual outgoing phase to have constant relative phase to incidence, whose unbounded parabola precludes the contact. **Limit.** The argument uses finite algebraic amplitudes and the odd-dimensional elementary outgoing kernel. Superalgebraic or analytic angular tails in an actual obstacle's multipole expansion do not give the finite transcendence-degree bound.

## 4. Positive measured distance for all convex obstacles in a fixed enclosure

Fix any nonzero pattern in the displayed class, with the incidence, frequency, and an enclosing ball \(B_R\) fixed. Its \(L^2(\mathbb S^{n-1})\) distance from the columns of **all** solid convex soft obstacles contained in \(B_R\) is strictly positive. No lower bounds on inradius, smoothness or distance to the proposed point sources are required.

Suppose a sequence of such columns converges to the finite-source pattern. Extract a nonempty compact convex Hausdorff limit \(K\) (a sequence of empty obstacles would give zero columns). Work on a larger ball that also surrounds all source points. The physical zero-extended total fields have uniformly bounded \(H^1\) norms there: otherwise normalize to norm one. On a free collar of a fixed outer measuring sphere elliptic estimates give compact Cauchy data. Its normalized far column tends to zero; the normalized incident field disappears. The exterior limit thus vanishes by radiation and Rellich, then throughout the connected complement of \(K\) by unique continuation. Compact subsets of the interior of any full-dimensional convex limit are eventually filled by the approximants. Since convex boundaries and lower-dimensional limits have zero volume, this limit is zero almost everywhere. Strong \(L^2\) convergence and the real energy identity with convergent collar traces contradict norm one, as in [the convex compactness argument](weak-convex-arrangements.md).

Let \(W\in H^1_{\mathrm{loc}}\) be an ensuing weak limit of the unnormalized fields, with outgoing continuation from the enclosing sphere. Away from \(K\) and the finite set of sources it equals the explicit finite-source total field \(U\), since the exterior of \(K\) stays connected after removing finitely many points. In \(\operatorname{int}K\) it is zero. By Experiments 1–3, \(\Omega=\{U\ne0\}\setminus\{a_j\}\) is connected: its omitted real analytic zero set away from the points has no hypersurface stratum, hence has local dimension at most \(n-2\). Given a path away from the points, finitely many local stratified charts and a small path perturbation avoid these strata. Equivalently this union of strata and points has zero \((n-1)\)-dimensional Hausdorff measure, whose removal leaves a path-connected complement by the radial two-segment argument in [the carrier construction](convex-fiber-from-data.md).

Locally in \(\Omega\), the quotient \(W/U\) is \(H^1\) and equals \(\mathbf1_{\mathbb R^n\setminus K}\) almost everywhere. Its gradient vanishes on its two level sets, so it is constant on the connected open \(\Omega\) and equals its outer value one. It follows \(W=U\) almost everywhere, because the excluded set has Lebesgue measure zero. Every nonzero finite-source superposition has a genuine point singularity: if all were removable its outgoing part would be entire and zero. A free Helmholtz solution that lies in local \(H^1\) throughout a punctured ball and agrees almost everywhere there with an \(H^1\) extension extends across the point as a free solution by the zero \(H^1\) capacity of a point. Test the weak equation after multiplying a compact smooth function by cutoffs vanishing near that point and converging in \(H^1\). This contradicts a genuine singularity, proving the positive distance.

The same proof applies to any fixed finite number of unknown convex components in a class for which the union of all subsequential limiting components has connected complement. Compact interior subsets of each full-dimensional component are eventually filled, all the remaining limiting pieces have zero volume, and the local indicator argument applies to their union. This includes the disjoint-projection and strong-convexity arrangements in the preceding note.

**What worked.** The continued finite-source field's nonzero set is connected everywhere off the source points, which forces any limiting solid to have zero volume. Local Sobolev energy then sees the remaining isolated multipole singularity. **Limit.** The distance is qualitative and depends on the proposed pattern, the enclosure, the frequency and the incidence.
