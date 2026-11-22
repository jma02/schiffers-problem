# An interior region common to every rival of a sphere, at arbitrary frequency

Fix \(N\ge3\), true obstacle \(B(c,a)\), incidence \(d\), and any \(k>0\). With either the soft or hard boundary condition, every admissible competitor with the same one-wave far field contains \(c\) in its interior. The same explicit shape of punctured near-equatorial region belongs to every rival for either condition. In normalized coordinates \(x=ka,\ y=k|p-c|,\ \theta=\angle(d,p-c)\), for each fixed \(M>0\) this region is
\[
  0<y<\epsilon(x,N,M),\qquad |\theta-\pi/2|< M\sqrt y .
\]
The proof shows existence of the common cutoff \(\epsilon\). It does not give a value for it. The argument extends the [planar disk result](disk-center.md) to spheres and allows a wider angular region than the one needed to exclude a \(C^2\) wall through the center.

## Experiment 1. Sum the large angular orders near the center

Set \(c=0\), normalize the incident phase at the center, and define \(\alpha=(N-2)/2>0,\ \nu=l+\alpha,\ s=x^2/(2y)\). Write \(H=H^{(1)}\) and \(\sigma=-1\) for soft or \(+1\) for hard. The continued total field is
\[
 U=e^{iy\cos\theta}+
 2^\alpha\Gamma(\alpha)y^{-\alpha}
 \sum_{l\ge0} \nu i^l C_l^\alpha(\cos\theta)c_l H_\nu(y).
\]
Here \(c_l=-J_\nu(x)/H_\nu(x)\) in the soft case. In the hard case the ratio uses derivatives of \(x^{-\alpha}J_\nu(x)\) and \(x^{-\alpha}H_\nu(x)\) instead. This converges with all fixed-order derivatives on compact subannuli of \(y>0\). Equality with a rival's physical field follows throughout the rival's connected exterior punctured at the origin by Rellich and unique continuation. [Plane-wave expansion](https://dlmf.nist.gov/10.23.E9) · [Punctured continuation](modes.md)

For \(l\) sufficiently large the coefficients at the fixed argument \(x\) satisfy
\[
 c_l=(\sigma+o_l(1))\,\frac{i\pi(x/2)^{2\nu}}{\Gamma(\nu+1)\Gamma(\nu)}.
\]
For the hard case the two logarithmic radial derivatives are asymptotic to \(l/x\) and \(-(l+2\alpha)/x\). To control \(Y_\nu(y)\) uniformly in \(l\) at the *moving* argument \(y\), put \(D_\nu=-\pi(y/2)^\nu Y_\nu(y)/\Gamma(\nu)\). At each fixed positive order \(D_\nu(y)\to1\). Its exact order recurrence for \(\nu>1\) is
\[
  D_{\nu+1}=D_\nu-\frac{y^2 D_{\nu-1}}{4\nu(\nu-1)} .
\]
Start at any two consecutive orders \(l_0+\alpha,l_0+1+\alpha>1\). Iteration bounds all subsequent \(|D_\nu|\) by the initial maximum times \(\prod_{\nu}(1+y^2/[4\nu(\nu-1)])\), uniformly bounded for \(0<y<1\). Summing the increments now gives \(\sup_{l\ge l_0}|D_{l+\alpha}(y)-1|=o_y(1)\). The series for \(J_\nu(y)\) bounds \(|J_\nu(y)|\le (y/2)^\nu e^{y^2/4}/\Gamma(\nu+1)\). Replacing \(Y_\nu\) by \(H_\nu/i\) thus has another uniformly vanishing relative error for these orders. It follows that
\[
 \nu c_l H_\nu(y) =
 \frac{\sigma s^\nu}{\Gamma(\nu)}(1+e_l)(1+e_{l,y}),
 \quad e_l\longrightarrow0,\qquad
 \sup_{l\ge l_0}|e_{l,y}|\longrightarrow0 .
\]
Each of the finitely many excluded orders grows at most polynomially in \(1/y\) times \(1+|\log y|\). [Bessel large-order estimates](https://dlmf.nist.gov/10.19) · [Small-argument limits](https://dlmf.nist.gov/10.7) · [Order recurrences](https://dlmf.nist.gov/10.6)

Uniformly for \(\pi/4\le\theta\le3\pi/4\), the first Darboux term and the gamma-ratio asymptotic give
\[
 \frac{C_l^\alpha(\cos\theta)}{\Gamma(l+\alpha)}
 =
 \frac{2}{\Gamma(\alpha)(2\sin\theta)^\alpha\,l!}
 \left\{\cos\big(l\theta+\alpha(\theta-\pi/2)\big)+O(1/l)\right\}.
\]
The uniform error here is additive, so zeros of the cosine cause no loss of control. [Gegenbauer asymptotics](https://dlmf.nist.gov/18.15.E10)

Put \(b=\alpha(\theta-\pi/2)\). Summing the two oscillatory parts of the cosine by their exponential generating functions gives
\[
 U=\sigma(s/y)^\alpha(\sin\theta)^{-\alpha}
 \left\{e^{ib}\exp(i s e^{i\theta})+
        e^{-ib}\exp(i s e^{-i\theta})\right\}
       +o\!\left((s/y)^\alpha e^s\right).
\]
The stated little-o is uniform on the displayed angular interval. To justify it, split the sum at a fixed large order so the \(e_l\) and \(1/l\) errors are uniformly small on the tail, and use \(\sum s^l/l!=e^s\). Each finite initial part and the incident wave grow subexponentially. In the region \(|\theta-\pi/2|\le M\sqrt y\), the larger exponential has magnitude \(e^{s\sin\theta}\ge e^s e^{-x^2M^2/4}\), while the other decays. Consequently
\[
  |U|=(s/y)^\alpha e^{s\sin\theta}(1+o(1))
\]
uniformly there.

**What worked.** The growth persists at latitudes deviating by \(O(\sqrt y)\). Keeping the dimension-dependent factor \((s/y)^\alpha\) and using a uniform small-argument bound make the calculation apply to all \(N\ge3\) and either boundary condition.

**Where it stops.** On fixed oblique rays, the absolute summation error can exceed the predicted main term. The formula supplies a positive radius of a zero-free region near the singularity. It has no implication by itself for intermediate radii on a proposed path to the physical sphere.

## Experiment 2. Exclude a smooth competitor boundary through the center

If \(c\) were exterior to the rival, transverse approach to \(c\) inside the exterior would give unbounded field, contrary to local regularity. If \(c\) belonged to its boundary and an equatorial vector were transverse to the tangent plane, a signed equatorial ray would point into the exterior and give the same contradiction. Otherwise the tangent plane is the equatorial hyperplane. Write the boundary locally as \(z=q(\xi)\), \(z=(p-c)\cdot d\), where \(\xi\perp d\), \(q(0)=0,\ \nabla q(0)=0\). Since the graph is \(C^2\), \(|q(\xi)|\le C|\xi|^2\). The parabolic approach \(z=\pm(C+1)|\xi|^2\) on the exterior side has \(\theta-\pi/2=O(y)\) and lies in the region of the asymptotic. This also contradicts continuity of the physical exterior field up to the smooth rival wall. Hence \(c\) lies in the rival interior.

For the soft boundary all rival wall points away from \(c\) are zeros of \(U\). For the chosen \(M\), choose \(\epsilon\) from the uniform asymptotic so that no such zero occurs in the specified region and \(M\sqrt\epsilon<\pi/4\). This region is connected because the equatorial \((N-2)\)-sphere is connected. It meets the rival near its interior point \(c\) and is disjoint from the rival boundary. Hence every point in the region is inside the rival.

**What worked.** Strict interior membership and a competitor-independent equatorial region follow at every size and frequency.

**Where it stops.** A larger connected zero-free set would be needed to force contact with the true wall. Extra disjoint obstacles outside that wall would require a further argument even after a core component was identified.

## Experiment 3. A common interior region for the hard boundary condition

The same asymptotic method controls the meridional derivatives. Denote the dominant term of Experiment 1 by
\[
 L=\sigma(s/y)^\alpha(\sin\theta)^{-\alpha} e^{-ib}\exp(i s e^{-i\theta}).
\]
Within \(|\theta-\pi/2|\le M\sqrt y\) one has uniformly
\[
 \frac{y\,\partial_y U}{sL}=-i e^{-i\theta}+o(1),\qquad
 \frac{\partial_\theta U}{sL}=e^{-i\theta}+o(1).
\]
Here the error bounds can be obtained by differentiating the exact series termwise *before* using asymptotics. For the radial derivative,
\[
 y\,\partial_y (y^{-\alpha}H_\nu)=
 y^{-\alpha}\big(-(\nu+\alpha)H_\nu+y H_{\nu-1}\big).
\]
By the preceding uniform estimate applied to consecutive orders sufficiently large, \(|yH_{\nu-1}/H_\nu|\le C y^2/(\nu-1)\). Consequently the leading radial multiplier in degree \(l\) is \(-l\), with bounded additive error. For the angular derivative use \(\partial_\theta C_l^\alpha=-2\alpha\sin\theta\,C_{l-1}^{\alpha+1}\). Darboux at parameter \(\alpha+1\) shows that the cosine inside the earlier normalized angular expansion is replaced by \(-l\sin(l\theta+b)+O(1)\). In detail its new phase is \(l\theta+b-\pi/2\), and its leading coefficient gains the factor \(-l(1+O(1/l))\). [Gegenbauer derivative](https://dlmf.nist.gov/18.9.E19)

The error from the fixed coefficient \(e_l\) is also \(o(se^s)\) at this scale, by splitting the sum as before and using \(\sum l s^l/l!=se^s\). Summing the dominant angular exponential with multiplier \(l\) gives \(i s e^{-i\theta}\exp(i s e^{-i\theta})\), and the angular derivative has the additional multiplier \(-i\). This proves the two asymptotics. In particular \(\Im(\overline{\partial_y U}\,\partial_\theta U)\sim s^2 |L|^2/y>0\) there. Both real meridional directions are spanned by the real and imaginary gradients of \(U\).

Take a cutoff small enough that this rank condition holds throughout the open region. At every point of a hypothetical Neumann wall inside it, both meridional directions must be tangent to the wall. Fix an azimuth, meaning a unit transverse direction, at one such point. Its open meridional slice of the region is connected. Within that slice the wall intersection is relatively closed, and it is also relatively open: the local flows of the smooth fields \(\partial_y\) and \(\partial_\theta\) stay in the wall by tangency, and their two flow coordinates cover an open meridional neighborhood. Hence the full slice would be in the wall, all the way inward toward the interior point \(c\). This is impossible. The region is disjoint from every hard rival boundary and is contained in its interior by connectedness, as for the soft case.

**What worked.** The two leading derivatives have a relative phase of one quarter turn, keeping them real-linearly independent. This makes the center result for a hard obstacle quantitative in the same geometric sense as the soft result.

**Where it stops.** The method controls the derivatives in a shrinking angular region near the center. It does not test the meridional determinant all the way to the true boundary.

## Experiment 4. Finitely many arbitrary hard rivals for a sphere at every frequency

In every \(N\ge3\) the fiber of one prescribed complex column of a true hard ball is finite, allowing every bounded \(C^2\) competitor with connected exterior. For the soft case a [finite ambiguity result](finitely-many.md) also applies to general true shapes.

Every competitor is a body of revolution about the true incident axis, by [one-column zonal symmetry](zonal-data.md), and all competitors lie in some \(B_R\) by the [common enclosure](reciprocity-and-confinement.md). Fix a plane through that axis and write its Cartesian coordinates as \((z,\rho)\), with signed transverse coordinate \(\rho\). Set
\[
 W(z,\rho)=\Im(\overline{\partial_z U}\,\partial_\rho U).
\]
The restricted \(U\) is real analytic on the punctured plane, as is \(W\). Off the axis every candidate normal lies in the meridian plane. Every meridian wall point has \(W=0\), since the hard boundary annihilates both real gradients in the common normal direction. Continuity gives the condition on the axis as well. By Experiment 3 the function \(y\mapsto W(0,y)\) on the positive equatorial ray has no zeros at sufficiently small radii. Its zeros up to radius \(R\) form a finite set.

At each such equatorial zero \(p\), there are finitely many candidate wall germs through \(p\). Indeed select a real phase component \(v\) of \(U\) vanishing at \(p\). It is nontrivial, since a real linear relation between the two components would continue to infinity where the incident plane wave has varying phase. With \(\rho>0\) it solves
\[
  \partial_{\rho\rho}v+\partial_{zz}v+(N-2)\rho^{-1}\partial_\rho v+v=0
\]
in the normalized coordinates. Its leading nonzero homogeneous Taylor polynomial at \(p\) has positive degree \(m\) and is harmonic, because the additional analytic first-order term contributes only from degree \(m-1\). Therefore the zero-normal-derivative condition on the leading polynomial allows at most \(m\) tangent lines. The [planar wall-germ proof](planar-wall-germs.md) then gives at most one wall germ for each tangent. Its singular first-order graph ODE uses only analyticity of \(v\), its leading harmonic polynomial, and tangency to \(\nabla v\), all present here.

That germ determines the full connected wall component of a rival. In the open meridional half-plane two candidate curves sharing a germ continue to agree at every limiting common point with positive \(\rho\) by the same uniqueness for the limiting tangent. At an axial boundary point a smooth rotationally invariant wall has its normal parallel to \(d\): the stabilizer rotates its full transverse tangent space and fixes only axial vectors. The wall near that point is consequently a single graph of \(z\) over the transverse disk. In the closed meridional half-plane its profile has just one arc ending at that pole, with no further half-plane branch. More explicitly the quotient of a compact connected rotational wall by transverse rotations is a compact connected one-manifold: off the axis it is the smooth meridional curve, and each pole has a half-interval neighborhood just described. The quotient is either a circle or a closed interval. Thus continuation from an interior germ identifies the full quotient, hence the full wall, in both cases.

For every rival the connected component of its obstacle containing the center has a boundary wall surrounding the center. One may also see this by Jordan–Brouwer separation: each smooth connected boundary component divides the ambient space into an unbounded and a bounded side. The globally connected exterior, meeting infinity, cannot meet the bounded side of any such component; otherwise an exterior path would cross that wall. Locally the exterior side is therefore its unbounded side, so its bounded side is filled by the obstacle, with no other boundary components there. It follows that the rival is a union of the filled bounded sides of its pairwise disjoint walls. Its center-enclosing wall intersects the positive equatorial ray. Hence there are only finitely many possible center-enclosing walls, by the finite list of intersection points and the uniqueness of germs just proved. Their bounded interiors contain a common \(B_\delta\); all candidate boundaries thus lie in one compact annulus \(\delta\le |p|\le R\).

Finally \(W\) is nontrivial by Experiment 3, so its zero set on that compact meridional annulus is a compact semianalytic set of dimension at most one. It is a finite graph by subanalytic triangulation. Reflect a half-plane wall profile across the axis. For an interval whose endpoints are poles this gives an embedded circle, and for an off-axis closed profile it gives two disjoint embedded circles. The graph contains only finitely many such circles as subsets, because a circle meeting an edge interior contains that whole edge interior by openness and closedness there. Rotating the closed-half-plane part recovers the wall. Thus there are finitely many walls and finitely many possible unions. [Subanalytic triangulation](https://doi.org/10.1007/BF01403128) · [Planar finite-fiber argument](finite-elliptic-fibers.md)

**What worked.** Center control converts a compact-annulus argument into a global finite count, including for hard spherical data where the three-dimensional Frobenius determinant vanishes identically. The meridional determinant retains information about every candidate.

**Where it stops.** The finite graph may contain multiple cycles. Counting the cycles does not decide which additional ones satisfy both Neumann conditions everywhere, or exclude multiple core walls.

## Experiment 5. Test an equatorial path across the true soft sphere

The [deterministic floating-point search](equator-roots.py) samples \(5\le x\le35\) in steps of \(0.1\) and \(y/x\) on grids of 256 points in \([0.35,0.985]\) and 480 in \([1.015,4]\). It computes the exact partial-wave expansion truncated at \(\lfloor x+12\sqrt x+25\rfloor\) with backward recurrence for the regular Bessel factors. No cell had nonzero winding of the four sampled complex values about zero. Additional sampled \(x\) through 60 showed negative real part inside and positive real part outside along the equator. On the grid \(1.05\le y/x\le8\) the maximum of \((y/x)|U-1|\) was 0.974 at \(x=2\), 0.913 at \(x=10\), and 0.776 at \(x=60\). These tests suggest a potential equatorial bound for the scattered wave, but do not certify an inequality between grid points or as \(x\to\infty\).

The [independent axial interval test](axis-zeros.md) gives a rigorous obstruction to using the downstream axis as the universal path. At \(x\approx1.0623174417382931\) and \(y\approx0.0626137761718491\) the continued physical soft field has a second zero on that axis. Its second derivative excludes this particular zero from every \(C^2\) rival wall.

**What worked.** The interior derivative asymptotic and the exact incidence geometry explain why the equator can work even when an axial path has extra zeros.

**Where it stops.** The sign of the real part along the whole equator is only numerical for arbitrary \(x\). A proof that the equatorial path forces contact would still leave possible disjoint toroidal walls outside the true sphere.
