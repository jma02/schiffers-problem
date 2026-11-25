# Standing waves, real multiplicity, and singular incoming directions

Fix the wavenumber. Write \(u_d=e^{ikx\cdot d}+w_d\) for a physical total field, with \(w_d\) outgoing. One complex measurement gives both real components. The experiment asks what happens when symmetry supplies the opposite incident direction.

## 1. A reversal symmetry improves the one-wave enclosure criterion

Suppose two bounded admissible obstacles are both invariant under the same Euclidean isometry whose orthogonal part sends \(d\) to \(-d\). This includes central inversion about a common point. Covariance of the forward problem supplies the entire column at \(-d\) from the column at \(d\), up to a known constant incident phase and the observation-dependent translation phase. Consequently, equality at \(d\) implies equality at both directions.

For any nonempty bounded \(C^2\) obstacle, the four functions

\[
\operatorname{Re}u_d,\quad\operatorname{Im}u_d,\quad
\operatorname{Re}u_{-d},\quad\operatorname{Im}u_{-d}
\]

are real-linearly independent on every exterior open set, for either boundary condition. To prove this, suppose \(\operatorname{Re}(A u_d+B u_{-d})=0\) there. It vanishes on the connected exterior by unique continuation. The scattered parts decay at infinity. Along the line in direction \(d\), the incident part is periodic in the axial coordinate. Its real part must vanish identically. Thus \(B=-\bar A\), and \(A w_d+B w_{-d}\) is a purely imaginary outgoing solution on the exterior. Such a solution is zero. For example, the Sommerfeld condition on a fixed-phase field gives decay \(o(r^{-(N-1)/2})\) of the field itself by taking its imaginary component after removing the phase, and then Rellich applies. It follows that the incident standing wave \(2i\operatorname{Im}(A e^{ikx\cdot d})\) already satisfies the obstacle boundary condition.

If \(A\ne0\), its Dirichlet zero set is a union of parallel planes. No connected component of a compact embedded boundary hypersurface can lie in one plane, since it would be relatively open there. For the Neumann condition let \(\nu\) be the boundary normal. On the open set where \(\nu\cdot d\ne0\), the axial derivative of the standing wave must vanish. This puts the local boundary in a plane orthogonal to \(d\), so \(\nu\cdot d=\pm1\) there. Hence \(\nu\cdot d\in\{-1,0,1\}\) everywhere. On each connected component it is constant. A component on which it equals \(\pm1\) would lie in one plane. A component on which it is zero cannot have a maximum of its axial coordinate, whose tangential gradient is then the nonzero vector \(d\). Thus \(A=B=0\).

For two different sound-soft obstacles with matching measurements, the four restrictions belong to the real Dirichlet eigenspace at \(k^2\) on a single discrepancy component \(C\), as in [the discrepancy argument](phase.md). The argument applies to one fixed component for both directions. Since \(\lambda_1(C)\) is simple, \(\lambda_5(C)\le k^2\). Therefore a common container \(\Omega\) for these components with **\(\lambda_5(\Omega)>k^2\)** guarantees uniqueness from the one prescribed wave. A common enclosing ball is one such container. For disks this gives \(kR<j_{2,1}\simeq5.1356\). For three-dimensional balls it gives \(kR<j_{5/2,1}\simeq5.7635\). The values follow by listing the radial ground states by angular degree, using the usual Bessel zeros. [Bessel zero locations and interlacing](https://dlmf.nist.gov/10.21)

**What worked.** Incoming waves from \(d\) and \(-d\) have only two independent real incident parts. The outgoing condition recovers two further independent real total fields, since the sole possible cancellation would produce an invisible sinusoidal standing wave. **Where it stops.** The reversal must be a symmetry of both candidates. Reciprocal symmetry of an arbitrary far-field kernel exchanges incident and observation variables and gives no such opposite column. The Dirichlet eigenvalue comparison supplies a frequency range. Four independent Neumann fields on a regular shell alone give no enclosure estimate.

## 2. Finite rotation groups

The same idea gives a fixed-frequency test for two sound-soft planar candidates sharing an order-\(q\) rotational symmetry about the same center. Their common incident orbit has \(q\) directions. When \(q\) is odd, it contains no antipodal pair, so the \(2q\) real total fields are independent. In fact if the real part of a complex linear combination vanished on an open set, its incident real part would decay at infinity. The latter is a finite plane-wave sum at the \(2q\) distinct directions \(\{\pm d_j\}\). Its mean squared modulus on expanding balls tends to the sum of squared coefficient moduli by the Riemann–Lebesgue lemma, forcing every coefficient to vanish. Thus a container with \(\lambda_{2q+1}>k^2\) guarantees uniqueness for one measured direction. This also applies to any symmetry orbit of size \(q\) with no antipodal directions, in any dimension.

For \(q=4\), all eight real total fields are independent. A proposed dependence again reduces to an invisible real standing wave, now at two antipodal pairs. All such nonzero waves have the form

\[
p(x)=a\cos(kd\cdot x+\alpha)+b\cos(ke\cdot x+\beta)
\]

with \(d,e\) independent, \(a,b\ge0\). If \(a>b\), choose a fixed \(v\) with \(e\cdot v=0\ne d\cdot v\). At every zero of \(p\), \(\partial_vp\ne0\). A compact embedded hypersurface in this level would project locally diffeomorphically onto \(v^\perp\), giving a nonempty compact open subset of a Euclidean space. The case \(b>a\) is symmetric. If \(a=b>0\), the cosine sum factors into cosines of the half sum and half difference. Its zero set is a locally finite union of hyperplanes in just two orientations. On a \(C^1\) hypersurface contained in it, the normal line has one of these two orientations everywhere. This is immediate off plane intersections, and follows at intersections by density since their codimension is two. Continuity then gives a single orientation per boundary component, again impossible for a compact component. Hence no such wave can be invisible for a smooth sound-soft obstacle. This proves the \(\lambda_9\) criterion for the quarter-turn symmetry. The calculation applies equally to two distinct antipodal pairs in other dimensions.

**What worked.** Finite symmetry groups can amplify one prescribed measurement. A two-pair standing wave has a zero set sufficiently rigid to preserve independence even though all the incident directions come in antipodal pairs. **Where it stops.** Many antipodal pairs can produce closed nodal curves. The next experiment realizes exactly that situation with smooth analytic obstacles.

## 3. Do extendible shell eigenfunctions have smooth incoming densities?

In the plane take any desired number \(L\ge2\) of distinct positive simple zeros \(a_1<\dots<a_L\) of \(J_0\). For an even integer \(M\) and unit vectors uniformly spaced around the circle set

\[
v_M(x)=M^{-1}\sum_{j=0}^{M-1}e^{ik d_j\cdot x}.
\]

This entire field is real by antipodal pairing. As \(M\to\infty\) it converges to \(J_0(k|x|)\) in \(C^2\) on compact disks. This is the Riemann-sum theorem applied uniformly to the smooth angular integrand and its first two spatial derivatives. [Bessel integral](https://dlmf.nist.gov/10.9)

Choose disjoint thin annuli about the radii \(a_j/k\) where the limiting radial derivatives are bounded away from zero and the limiting field has opposite signs at the two ends. Uniform convergence in \(C^1\) preserves these conditions for sufficiently large even \(M\). For each angle there is exactly one zero in each annulus. The analytic implicit function theorem gives \(L\) nested simple closed analytic nodal curves. The interiors are distinct sound-soft obstacles for which the same incident field \(v_M\) has identically **zero scattered field**. Between any two curves the restriction of \(v_M\) is a Dirichlet shell eigenfunction. Its unique entire extension has incoming density the sum of \(M\) point masses. Uniqueness of the density follows by injectivity of the distributional Fourier transform on the frequency sphere.

A version with only two atomic directions uses \(J_0(k|x|)+\epsilon\cos(kd\cdot x)\). Its incident density consists of normalized uniform measure and a pair of opposite atoms. For fixed \(L\) and sufficiently small nonzero real \(\epsilon\), the same uniform derivative argument produces \(L\) nested analytic curves.

**What worked.** These are physical obstacle examples with smooth nested walls, a finite-dimensional shell eigenspace, an entire continuation and singular incoming densities. They disprove smoothing of incoming data based on these properties alone. **Where it stops.** The fields are real standing waves. Their measurements are coherent sums of incidence columns. The constructions neither match the individual columns nor produce a single unpaired incoming plane wave. For one plane wave, independence of the two real parts remains a genuine additional constraint.
