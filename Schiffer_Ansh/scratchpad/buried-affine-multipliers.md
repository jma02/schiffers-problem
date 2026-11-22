# Directional pressure, non-star-shaped rivals, and the local multiplier obstruction

Fix a measured traveling plane wave, a \(C^2\) sound-soft outer solid \(G\), and a proposed strict rival \(K\subset H\Subset G\), with equal far field. The continued field is known on \(A=G\setminus\bar H\); write \(F=G\setminus K\). Its outer conormal is \(q_G\), and its unmeasured inner one is \(q_K\), both normals pointing out of the respective solid. Write \(D=\operatorname{diam}(G)\) and \(m_A=\int_A |U|^2\). All identities can be applied to any real phase and polarized into inequalities for the two measured quadratures.

## Experiment 1. A measured negative-definite inner pressure requirement

For a unit vector \(e\), any \(c\in\bar G\), and either boundary \(S\) with its solid normal, put

\[
 P_S(e,c)=\int_S ((x-c)\cdot e)(e\cdot\nu)|q|^2.
\]

An exact directional version of the shell Rellich identity gives

\[
 P_{\partial G}(e,c)-P_{\partial K}(e,c)
   =2\int_F |\partial_e U|^2
   \ge \frac{2\pi^2}{w_G(e)^2}\int_F |U|^2 ,
\]

where \(w_G(e)\) is the width between supporting hyperplanes normal to \(e\). For a real phase \(u\), use \(X=((x-c)\cdot e)e\). The current \(2(X\cdot\nabla u)\nabla u-X(|\nabla u|^2-k^2u^2)+u\nabla u\) has divergence \(2|\partial_eu|^2\). Both walls have zero trace, giving the claimed fluxes. Zero-extend \(u\) through every solid and beyond \(G\) into the enclosing slab, then apply the one-dimensional Dirichlet Poincaré inequality on each line. Sum the two real phase identities.

Consequently, for every buried rival, every \(e\), and every \(c\in\bar G\),

\[
 P_{\partial K}(e,c)\le D\int_{\partial G}|q_G|^2-\frac{2\pi^2}{D^2}m_A .
\]

This is a simultaneous negative-definiteness condition for the symmetric part of the tensor \(\int_{\partial K}(x-c)\otimes\nu_K\,|q_K|^2\) when the measured mass exceeds \(D^3\|q_G\|_2^2/(2\pi^2)\). It persists uniformly over all indicated centers. Directional widths and measured outer matrices yield tighter estimates.

## Experiment 2. Three classes beyond ordinary star-shaped obstacles

First suppose there exist \(c\in\bar G\) and a nonzero real symmetric positive semidefinite matrix \(B\) with \((B(x-c))\cdot\nu_K\ge0\) on the inner wall. Equivalently for smooth walls the solid is invariant under the inward flow \(x\mapsto c+e^{-tB}(x-c)\), \(t\ge0\). Diagonalizing \(B\) and adding the directional identities shows that the negative-definiteness test above excludes every such rival simultaneously, with unrestricted orientation, relative eigenvalues and rank. Positive definiteness contracts toward a point. Singular matrices allow completely general topology in the fixed directions.

For instance take \(B=e\otimes e\). It suffices that every line in direction \(e\) meet the solid in either the empty set or an interval containing that line's intersection with a single plane \(x\cdot e=a\). Vertical solid tori and solids centered on planar footprints with arbitrarily many holes satisfy this condition. In two dimensions the real-analytic oval

\[
 y^2\le(9-x^2)\big(1/100+(x^2-1)^2\big),\qquad |x|\le3 ,
\]

has centered vertical chords but no star center. It contains \((2,2)\) but excludes its midpoint with the origin. Its ordinary star kernel is convex and centrally symmetric if nonempty, forcing the origin to be a center. For the convexity assertion, the star kernel of a \(C^1\) solid is the intersection of the inward closed tangent half-spaces with the solid, equivalently the set of points from which the linear contraction preserves the entire solid. Directly, if two points are centers, the whole triangle they span with any point of the solid lies in the solid, proving convexity.

The chord centers may also lie on a Lipschitz graph \(t=a(x_\perp)\) instead of one hyperplane. With \(t=x\cdot e\), take \(X=(t-a(x_\perp))e\), which still has divergence one. Its current has bulk \(2|\partial_eu|^2-2\partial_eu\,\nabla a\cdot\nabla_\perp u\). The integral of the current over the shell controls the mass from below by

\[
 2\big(\gamma-L\sqrt{\gamma(k^2-\gamma)}\big)\int_F |U|^2,\qquad
 \gamma=\pi^2/w_G(e)^2,\quad L=\operatorname{Lip}(a).
\]

Here \(k^2>\gamma\), as required by existence of a nonzero bounded Dirichlet shell mode; the endpoint follows directly as well. Indeed \(s=\int|\partial_e U|^2/\int |U|^2\) lies in \([\gamma,k^2]\). Cauchy–Schwarz and \(\int_F|\nabla U|^2=k^2\int_F|U|^2\) give \(2s(1-L\sqrt{(k^2-s)/s})\), bounded below by its value at \(\gamma\) whenever that value is positive. A graph through every nonempty chord makes the inner term nonnegative. A global graph with the same Lipschitz bound can be clamped to the outer slab since it takes its required values there; the resulting outer budget is at most \(D\|q_G\|_2^2\). Lipschitz multipliers follow by smooth approximation in the integral identity.

Next, the full multiplier \(X=x-b+Tx\) for a skew-symmetric \(T\) has symmetric derivative the identity. Adding \((n-2)u\nabla u\) to its stress current yields exactly \(2k^2u^2\), and the wall flux is \((X\cdot\nu)|q|^2\). Invariance under this inward spiral flow admits even analytic solids with empty ordinary star kernel. In the plane take a boundary

\[
 R(t)e^{i(t+\tau\log R(t))},\qquad R(t)=\exp(\eta\cos 2t),\qquad 2\tau\eta>1 .
\]

The map \(re^{it}\mapsto re^{i(t+\tau\log r)}\) is a diffeomorphism of the punctured plane. It takes the radial body \(r\le R(t)\), containing a full disk about zero, to the desired solid and conjugates radial inward flow to \(-X\), \(X=x+\tau Jx\). The physical boundary's argument derivative is \(1-2\tau\eta\sin2t\), negative somewhere, so the origin fails the star-center wall condition. Central symmetry and kernel convexity exclude all ordinary star centers. In any dimension rotate the first two coordinates by angle \(\tau\log r\) and take \(R(\omega)=\exp(\eta(\omega_1^2-\omega_2^2))\); the equatorial slice and central symmetry give the same failure. A uniform bound on \(b,T\) provides a common outer budget. If \(G\) is a sphere centered at zero, \(Tx\) is tangent at its wall and every skew \(T\) costs zero there for a fixed \(b\).

Finally let \(H\) have disjoint known smooth components \(H_j\). The test can use independent vector fields and centers near each. On \(\partial H_j\) evaluate the full measured current from \(U,\nabla U\), retaining the \(U\)-dependent terms because the interface trace is free. Its outward flux equals the prescribed bulk energy on \(H_j\setminus K\) plus the inner-wall pressure. For the nondegenerate dilation or spiral multipliers both terms are nonnegative under the component's condition. A negative measured flux excludes that local geometry, regardless of other rooms. Alternatively patch the separate multipliers through the known region, retaining its measured transition integrals. Independently star-shaped components need not comprise a globally star-shaped solid, and the possible region between different components need not be nontrapping.

## Experiment 3. Physical high-index witness and the obstruction to universality

The [translated round core construction](buried-soft-dtn-completion.md) gives actual one-wave data for which \(m_A\) tends to infinity with \(G,k\) fixed and the trial ball \(H\) translated, at any prescribed large number of lower trial-core eigenvalues. Hence it rejects *all* positive-semidefinite affine-flow rivals of Experiment 2 simultaneously by the same one-column inequality, and enforces the simultaneous negative pressure requirement of Experiment 1 for every hypothetical buried rival. It also excludes the bounded-speed, bounded-offset multiplier classes and the chord graphs with a uniformly positive lower coefficient. In this spherical example unrestricted all-rival uniqueness follows from the [independent sphere theorem](soft-disk-angular-fibers.md). The multiplier supplies the stated geometric exclusions on its own.

At the exactly tangent endpoint \(H_0=B_L(Le)\), \(e\perp d\), an energy argument excludes **every** admissible \(K\subset\bar H_0\), independently of star-shapedness or a pressure sign. The reflected balls \(B_L(\pm Le)\) have disjoint interiors and touch only at the central pole. Each complement therefore retains at least half the non-square-integrable annular mass for every positive inner radius. Consequently \(\int_{G\setminus\bar H_0}|U|^2=\infty\). Any realizing soft \(C^2\) rival has locally finite \(H^1\) energy after zero extension across its wall, including the case where the pole lies on that wall. Unique continuation in the connected exterior of the trial ball would identify its total field throughout this known region, a contradiction. The single round trial can have any prescribed large subfrequency index. When the pole instead lies at strictly positive distance inside the trial, this argument yields a large finite mass and the shape conditions or a separate upper energy bound become relevant.

For a vector field selected solely from the trial enclosure \(H\), the premise \(X\cdot\nu_K\ge0\) on the wall of **every** admissible smooth \(K\Subset H\) forces \(X=0\) on \(H\). At each interior \(y\) and for every unit \(v\), a sufficiently small ball centered at \(y-hv\) has outward normal \(v\) at \(y\); apply the sign test to both \(v\) and \(-v\). Scalar Carleman weights whose wall sign is \(\partial_{\nu_K}\phi\ge0\) have the same obstruction for \(\nabla\phi\). Multipliers and scalar corrections vanishing in the entire hidden core reduce to identities on the known field in \(A\). They hold for any prescribed Helmholtz continuation in that collar, regardless of its extension to a rival.

There is a further sharp obstruction to rescuing uniform bulk coercivity by a lower-order correction. If \(H\) contains a smooth \(D'\Subset H\) with \(k^2\) a Dirichlet eigenvalue, apply the proposed *local* bulk estimate to its nonzero eigenfunction. A term proportional to the field vanishes on this wall, and \(X=0\) there. Its outer flux is zero, contradicting strict control of its positive mass by that flux. Such a smooth subdomain always exists for a ball \(H\) with \(\lambda_1(H)<k^2\), by shrinking a concentric ball. This tests exact local identities or estimates applying to all local Dirichlet solutions. It leaves open estimates that additionally exploit the physical incident wave at infinity or nonlocal restrictions on a realizable hidden mode.

**What worked.** Directional Poincaré coercivity permits singular affine multipliers and thus multiply connected, non-star-shaped families, uniformly over their orientation. The negative-pressure tensor is an unconditional necessary measurement consequence. Shifted round tests demonstrate both conclusions at high index.

**What failed.** An enclosure choosing the correct wall sign for every smooth competitor forces the first-order flux multiplier to vanish on that enclosure. A hidden Dirichlet resonator then rules out strictly positive geometry-independent interior mass control from that local current.
