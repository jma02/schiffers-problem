# Circle arrays and a local obstruction at crossings

## 1. Independent check of center and radius recovery

I checked the logarithmic transmutation, convex hull, and exposed sector arguments in [two-circles-reflection.md](two-circles-reflection.md) and their Robin generalization in [hard-ball-arrays.md](hard-ball-arrays.md).

* In logarithmic radius the transform has an integral term and a pointwise term. Integrating the second derivative in the integral by parts twice gives the required diagonal derivative \(2(K_t+K_s)(t,t)=q(t)-q(-t)\). The boundary term at zero vanishes in the soft problem by \(K(t,0)=0\). The hard Robin problem instead needs \(K_s(t,0)=pK(t,0)\) and \(K(0,0)=-2p\), which are exactly the displayed kernel conditions. Its two integral equations are Volterra on the triangle since nested integrals only involve smaller sums of the characteristic variables. These identities justify local gluing through a wall on real open sets.
* At a point that lies outside the new convex cap, the segment for the integral avoids the old caps in every other disk. Avoidance is open in the radius and direction by compactness. The entire overlap in the given open disk is connected, because it is the complement of a compact convex set contained in its interior. This gives agreement, hence single-valuedness, at every stage. For any compact subset of the complement of the limiting caps, a *single finite* stage suffices by decreasing compactness. Convexity of distance to the center hull controls the caps even on its boundary.
* If a vertex is absent from the intrinsic carrier, the Green contour can be put strictly on the opposite side of an exposing line. Its complex squared distance to the complexified outward sector has uniformly positive real part for the entire vertical angular strip, giving an unambiguous square root. The Green integral then has logarithmic growth \(O(e^{|s|/2})\), while at a suitably tilted real base angle one of the two tails of the incident wave grows with logarithm comparable to \(e^{|s|}\). Choosing the tilt even when the incidence is parallel to the exposing normal is important.
* On the exposed angular cap the Dirichlet, Neumann, or mixed-end radial basis gives real eigenvalues, eventually positive. The coefficients actually decrease faster than every power locally on the cap. Repeatedly integrate by parts in radius, using the fact that every power of the angular Laplacian preserves the homogeneous wall conditions. The continued radial energy \(|\phi|^2+|\phi'|^2/(\lambda+q(t))\) is decreasing once its denominator is positive. This makes the continued series uniformly summable on every inner ray. For \(N=2\) each fixed mode also tends to zero by its real-ray Bessel asymptotic. For \(N\ge3\) the inverse logarithmic radial weight alone suffices. Thus two radii at one exposed center are impossible, even if a pair of competing disks at other centers intersects.

The recovered extreme balls force every ball in an array whose true centers are all vertices. Any extra rival ball is an entire zero or zero-normal sphere in the true exterior. Such an entire regular spherical wave is a finite sum of regular partial waves by high-order angular energy, incompatible with the nondecaying incidence at infinity. This proves the stated comparison among ball arrays for all positive gaps. General rival boundaries and true interior centers do not follow from the exposed-sector argument alone.

## 2. Orthogonal circular Dirichlet arcs

Let a nonzero complex-valued real-analytic solution of \(\Delta u+k^2u=0\), \(k>0\), exist in a neighborhood of a point of transverse intersection of two finite Euclidean circles in the plane. Suppose it vanishes on arcs of both circles through that point. The crossing angle cannot be a right angle. A crossing whose smaller angle is \(\pi/3\) requires the two physical radii to coincide.

Send the two intersection points to \(0,\infty\) by a Möbius map and rotate and dilate to take the two circles to straight lines making their original angle and the image \(b\) of physical infinity to unit modulus. The transformed equation is
\[
 \Delta u+Qu=0,\qquad
 Q=C(1-2 b\cdot(x,y)+x^2+y^2)^{-2},\qquad C>0.
\]
The Möbius map is nonsingular in a neighborhood of the first crossing. Neither image line contains \(b\), since neither physical circle contains infinity. In particular at an orthogonal crossing take the two coordinate axes as the lines. Then \(Q_{xy}(0)=24C b_x b_y\ne0\).

Write \(u=\sum_{\ell\ge m}r^\ell P_\ell(\theta)\) and \(Q=\sum_{j\ge0}r^j Q_j(\theta)\), and choose the wedge \(0<\theta<\alpha\) between the lines. Each \(P_\ell\) has zero endpoint values. The first nonzero homogeneous polynomial is harmonic and gives \(P_m=c\sin(m\theta)\), \(c\ne0\), \(m\alpha\in\pi\mathbb Z\). Subsequent terms satisfy
\[
 P_\ell''+\ell^2P_\ell=-\sum_{j=0}^{\ell-m-2}Q_jP_{\ell-2-j}.
\]
For either angle in the statement \(P_{m+1}=0\), since this degree is nonresonant and has no source.

For \(\alpha=\pi/2\), \(m\) is even and \(P_{m+2}\) lies in the span of \(\sin(m\theta)\) and \(\sin((m+2)\theta)\). Project the forcing at degree \(m+4\) onto \(\sin((m+4)\theta)\). Its inner product must vanish by the endpoint conditions. The \(Q_0P_{m+2}\) term is orthogonal, as are the constant and \(\cos(2\theta)\) terms from \(Q_2P_m\). The remaining coefficient is a nonzero multiple of \(cQ_{xy}(0)\). Its angular integral is
\[
 \int_0^{\pi/2}\sin((m+4)\theta)\sin(2\theta)\sin(m\theta)\,d\theta
 =-\frac16+\frac{2}{(2m+2)(2m+6)}\ne0 .
\]
This contradicts the transformed PDE.

For \(\alpha=\pi/3\), \(m\) is a positive multiple of three. The projection at degree \(m+3\) reduces to that of \(Q_1P_m\). About the bisector of the wedge, the product \(\sin(m\theta)\sin((m+3)\theta)\) is odd. Its integral against \(\sin(\theta-\alpha/2)\) is
\[
 -\cos(\alpha/2)\left(\frac1{3^2-1}-\frac1{(2m+3)^2-1}\right)\ne0 ,
\]
by product-to-sum. Thus the gradient of \(Q\), parallel to \(b\), must be parallel to the bisector. Reflection in that line exchanges the two image lines and fixes \(b\). Its Möbius conjugate is an anti-Möbius map interchanging the two physical circles and fixing infinity. It acts by a Euclidean similarity. Being an involution, its scale is one, proving equality of the two radii.

**What worked.** Straightening both walls records their physical curvature through the transformed potential. Testing a resonant angular equation detects its mixed Hessian or first derivative at one point. A common analytic germ of two physical fields at an exposed equal-data crossing suffices, since each independently continues across its own analytic circular wall and the two germs agree on the open exterior wedge. The calculation does not assume any circular boundary beyond the two arcs.

**What failed.** For the sixty-degree case the first projection leaves the equal-radius configuration. Inversion of a circle at positive frequency does not by itself generate new zero circles, so this calculation does not exclude arbitrary crossing angles or remote smooth competitor walls.
