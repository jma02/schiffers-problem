# One wave identifies thin impenetrable plates under a local capacity test

Fix a filled \((N-1)\)-dimensional ellipsoid \(S\) in an affine hyperplane \(P\subset\mathbb R^N\), \(N\ge2\), an upper wavenumber \(K\), and a finite tube factor \(C_0>0\). Choose an orthonormal coordinate system in \(P\). In those coordinates use a grid of side \(\epsilon\) with an arbitrary translated origin. Denote its closed cubes by \(Q_i\) and their centers by \(c_i\). Fix \(r>\sqrt N+C_0+2\), independent of the grid size. Use the ordinary relative Dirichlet capacity in a ball, given by the infimum of \(\int|\nabla\phi|^2\) for \(\phi\in H^1_0\) at least one quasi-everywhere on the indicated compact set.

**Theorem.** There are finite \(A_*>0,\epsilon_*>0\), depending only on the fixed quantities above, such that the following suffices. The true admissible soft solid \(D\) lies in \(S_{C_0\epsilon}\) for \(0<\epsilon<\epsilon_*\). On every grid cube \(Q_i\subset S^\circ\), suppose
\[
 c_i^{\,D}=
 \operatorname{cap}_{B(c_i,\,2r\epsilon)}
       \big(\overline D\cap\overline B(c_i,r\epsilon)\big)
                              \ \ge\ A_*\,\epsilon^{N-1}.                \tag{1}
\]
Then a single plane wave at every \(0<k\le K\) and any direction identifies \(D\) among **all admissible sound-soft competitors**. The true solid can be disconnected with arbitrarily many components. The rival has no initial size, shape or component restrictions. Condition (1) involves only the true geometry, and it allows a projected material fraction tending to zero.

## Experiment 1. Estimate a true field's trace using capacity in one cell

Let \(v\in H^1(B(c_i,2r\epsilon))\) vanish quasi-everywhere on the compact material in the smaller ball. Physical zero-extended soft fields satisfy this since each individual true wall is smooth and has zero trace. Write \(m_i\) for the volume average over the larger ball. If \(m_i\ne0\), take a smooth cutoff \(\eta\) of gradient \(O(\epsilon^{-1})\), compactly supported in the larger ball and identically one in a neighborhood of the smaller closed ball. The real test \(\eta\,\Re(1-v/m_i)\) equals one on the material. The ball Poincaré inequality then gives
\[
     c_i^{\,D}|m_i|^2\le C\int_{B(c_i,2r\epsilon)}|\nabla v|^2 .
\]
The same bound with zero left side holds for \(m_i=0\). Scaling the ordinary flat-interior trace inequality for \(v-m_i\) and applying the same Poincaré inequality gives
\[
 \int_{Q_i}|v|^2\,dS
      \le C\left(\epsilon+
                 \frac{\epsilon^{N-1}}{c_i^{\,D}}\right)
                           \int_{B(c_i,2r\epsilon)}|\nabla v|^2.         \tag{2}
\]
Each point belongs to only \(C_{N,r}\) enlarged balls. A fixed compact inner subset \(S'\subset S^\circ\) is covered by cubes contained in \(S^\circ\) for every sufficiently fine translated grid. Consequently (1) with constant \(A\) yields
\[
            \int_{S'}|v|^2\,dS
       \le C_{N,r}(\epsilon+A^{-1})\|\nabla v\|_{L^2(B_T)}^2           \tag{3}
\]
on a fixed enclosing ball \(B_T\). The estimate is entirely local in the solid; a single connected piece of material may contribute to adjacent cells.

**What worked.** The \(L^2\) trace on an entire cell depends on condenser capacity, even when the projected material misses nearly every normal line. No boundary chart constants for the micro-obstacles enter. **Where coverage arguments lose information.** A projected set of tiny area can have enough capacity per cell to control the trace at the critical scaling.

## Experiment 2. Infer a fixed finite threshold for actual impenetrable solids

If there were no pair of thresholds, take failing geometries indexed by \(j\) with \(A_j\ge j\), \(0<\epsilon_j<1/j\), an unequal soft rival for the same single wave, and wavenumbers/directions in the prescribed ranges. Along a subsequence the directions and wavenumbers converge. A zero wavenumber limit is excluded by scaling all true obstacles into balls of uniformly vanishing radius at unit wavenumber and applying the [small relative capacity result](capacity.md). Normalize a translation phase as needed.

In the positive-wavenumber case the zero-extended true fields \(v_j\) are bounded in \(H^1\) on a common ball. This uniform estimate only uses confinement to shrinking neighborhoods of a fixed nonseparating zero-volume carrier. Indeed an unbounded sequence normalized by its norm has vanishing incident data, zero outgoing far field in the limit by the imaginary flux identity, and zero limit off \(S\) by Rellich and continuation. Zero volume and the fixed-ball Gårding bound contradict unit norms. Uniform outer decay and compact interior convergence off \(S\) follow by the exterior representation. [Arbitrary-geometry carrier compactness](thin-carrier-data.md)

The weak \(H^1\) limit has zero trace throughout \(S^\circ\) by (3), applied on an exhaustion. It solves the Helmholtz equation off \(S\) and the outgoing problem for the limiting incident wave. The ellipsoid rim has zero local \(H^1\) capacity, so this is the unique finite-energy physical ideal Dirichlet screen field. Equivalently test against smooth compact functions supported off the closed screen and use density in the zero-trace space. Its complex nodal set off \(S\) has codimension at least two and its nonzero exterior is path connected. [Ideal ellipsoidal screen and lip trace space](soft-ellipsoidal-screens.md)

Every fixed nonzero limit point off \(S\) has a compact nonzero path, with positive screen clearance, to a far sphere in the exterior. For all sufficiently large \(j\) this path lies in the true exterior and remains nonzero. A first encounter along it with an equal-data soft rival would be at a point of zero true field, by Rellich and zero trace, so the point belongs to the unbounded joint exterior. Uniform outgoing decay bounds all rivals in the same large ball by the exposed farthest-point argument. Since the discarded set consisting of \(S\) and the limit nodal set has zero volume, dominated convergence shows that the volume of the filled union of each true and rival pair tends to zero. Every unequal soft pair requires a bounded discrepancy component of volume at least \(2\omega_N(j_{N/2-1,1}/k)^N\), contradicting the positive uniform bound on this band. [Joint-exterior and volume proof](finitely-many.md)

**What worked.** A contradiction with \(A_j\to\infty\) and \(\epsilon_j\to0\) proves the existence of two fixed finite thresholds. One then uses \(A_*\) at every mesh size; a diverging capacity density in the actual family is unnecessary. **Where it stops.** This compactness proof provides no numerical \(A_*\) or \(\epsilon_*\). The ellipsoidal hypothesis enters via the known one-wave nonzero-path result for the limiting ideal screen.

The criterion also allows missing cells. Fix any \(\beta>0\). At a coarser mesh \(\rho\ge\epsilon\), require only that in each coarse cube compactly inside \(S^\circ\), the union of good fine cells satisfying (1) occupies at least a \(\beta\) fraction of its plane measure. There are fixed finite \(A_*\) and positive maximum coarse and fine mesh sizes that imply the same conclusion. In a countersequence take the coarse and fine meshes tending to zero. On compact inner subsets the indicators of good fine cells converge weak-* along a subsequence to some \(\theta\ge\beta\), by testing nonnegative continuous functions on the complete coarse cubes, with a negligible boundary strip and uniformly small oscillation of the test. Sum (2) only over good fine cells. Compact \(L^2\) plane trace of the bounded fields implies strong \(L^1\) convergence of their squared traces, so (3) on that union gives \(\int_{S'}\theta|u|^2=0\) on inner subsets. This again gives the full ideal Dirichlet trace. In this argument choose the good fine set as the union of complete fine cells inside the footprint; the enlargements keep bounded overlap independently of both grid translations.

## Experiment 3. Critical perforations with finite opacity and vanishing projected area

Place one closed ball centered at \(c_i\) in each complete in-footprint grid cell, with outer condenser radius \(b=\epsilon/8\). Choose its physical radius \(a_i<b\) so its capacity relative to \(B(c_i,b)\) equals \(\alpha\epsilon^{N-1}\) for a fixed large constant \(\alpha\). In \(N=2\) this yields \(a_i=b\exp[-2\pi/(\alpha\epsilon)]\). In \(N>2\),
\[
 (N-2)|\mathbb S^{N-1}|\,
             (a_i^{2-N}-b^{2-N})^{-1}=\alpha\epsilon^{N-1}.
\]
Replacing the outer radius \(b\) by \(2r\epsilon\) changes the reciprocal capacity by \(O_{N,r}(\epsilon^{2-N})\) when \(N>2\), and by \(O_r(1)\) when \(N=2\). This change is \(o(1)\) relative to the original reciprocal \(1/(\alpha\epsilon^{N-1})\) for each fixed \(\alpha\). Hence (1) holds for \(\alpha>2A_*\) at every sufficiently fine mesh. Adjacent balls are disjoint eventually and the resulting exterior is connected. We have \(a_i/\epsilon\to0\) in all dimensions, so the total projected area divided by the footprint area tends to zero.

For clarity, the actual surface opacity of this grid is the finite \(\alpha\). Let \(\chi_\epsilon\) be zero in the balls, equal to one outside the disjoint \(b\)-balls and radially harmonic in the annuli. It converges strongly to one in \(L^2\) on a fixed ball because the union of the outer \(b\)-balls has volume \(O(\epsilon)\). Its total Dirichlet energy is \(\sum_i\alpha\epsilon^{N-1}=O(1)\), so \(\nabla\chi_\epsilon\rightharpoonup0\). For \(v_\epsilon\) bounded in \(H^1\) and zero on the true balls, integration by parts on these annuli gives
\[
       \int\nabla\chi_\epsilon\cdot\nabla v_\epsilon
          =\sum_i \alpha\epsilon^{N-1}
                       \operatorname{avg}_{\partial B(c_i,b)}v_\epsilon .
\]
The difference between the sphere and plane-cell averages is bounded by \(C\epsilon^{(2-N)/2}\|\nabla v_\epsilon\|_{L^2(B(c_i,2r\epsilon))}\), by scaling the two fixed trace inequalities after subtracting the ball mean. Sum with cell weights using Cauchy–Schwarz and finite overlap to bound the difference by \(C\alpha\sqrt\epsilon\|\nabla v_\epsilon\|_2\). The sum of plane-cell averages times cell area converges to \(\int_S v\,dS\) for a weak \(H^1\) limit, using compact \(L^2\) trace and the vanishing measure of the uncovered boundary strip.

Test the physical soft array equation by \(\chi_\epsilon\phi\) for fixed smooth \(\phi\). Apply the displayed identity to \(v_\epsilon=u_\epsilon\phi\); the extra term \(\int u_\epsilon\nabla\chi_\epsilon\cdot\nabla\phi\to0\) by strong interior \(L^2\) and weak gradient convergence. The unweighted gradient term, mass, and outer radiation condition converge as usual by compactness and \(\chi_\epsilon=1\) on a free collar. The limit equation is precisely \((-\Delta+\alpha\delta_P-k^2)u=0\) with density \(\alpha1_S\) on the plane. The nonzero finite screen solution is unique. Thus even a sequence whose tested limiting sheet is semitransparent at finite strength consists eventually of individually identifiable impenetrable solids. [Flat finite-coupling screen](flat-delta-screen.md)

**What worked.** Exact radial correctors distinguish the geometric critical-capacity scale from an ideal opaque limit. The finite-geometry theorem in Experiment 2 does not require these correctors or periodicity. **Where it stops.** A positive density below the sufficient threshold need not satisfy (1). Dilute critical arrays in the plane admit a complementary small-loading proof. [Logarithmic room transfer](logarithmic-disk-arrays.md)
