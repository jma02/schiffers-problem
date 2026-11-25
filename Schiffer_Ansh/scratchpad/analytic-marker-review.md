# Meridional walls and analytic markers in every dimension

Fix a real wavenumber \(k>0\), one incident direction \(d\), and the full complex far field in Problem 1. A body of revolution below is invariant under all rotations of the \(N-1\) transverse coordinates about some line. We use its planar meridional profile off that line. In two dimensions the corresponding arguments simply take place in a planar graph box. The axis can be translated and rotated throughout the statements.

## 1. An unrestricted-competitor inclusion at any frequency

Suppose \(D\) is a \(C^2\) body of revolution whose boundary profile away from the axis contains **no relatively open analytic arc**. Under the sound-hard condition every admissible \(K\) giving the same data satisfies \(D\subseteq K\). Consequently one wave identifies \(D\) within the class of all such obstacles, even when their axes are different and unknown. The same assertion for sound-soft walls follows either by the exposed-patch theorem or by restricting a scalar trace to each meridian. This is particularly useful for hard obstacles in \(N\ge4\): their transverse spherical orbits themselves contain analytic two-disks.

If \(D\not\subseteq K\), there is an open ball of \(D\) in the exterior of \(K\), by regular openness. Follow a path in that connected exterior from infinity to the ball up to the first meeting with \(\overline D\). A small one-sided chart at the contact, still in the exterior of \(K\), exposes a relatively open piece of \(\partial D\) to the unbounded joint exterior. Indeed its connected exterior side meets the part of the path before the meeting. Reduce the patch to positive cylindrical radius. By Rellich and continuation, the analytic real component \(v=\Re u_K\) satisfies the homogeneous Neumann condition on this patch.

Use coordinates \(x=ze+\rho w\), with \(e\) the axial unit vector, \(\rho>0,\ w\in S^{N-2}\), origin on the axis. In a product chart of meridional variables and a small open azimuthal patch, the true wall is the same meridional \(C^2\) curve \(\gamma\) at every azimuth. Its normal lies in the meridional plane. Fix any such \(w\). The two components \((v_z,v_\rho)\), evaluated at \((z,\rho,w)\), form a real-analytic vector field of the meridional variables. It is tangent to \(\gamma\). If it were nonzero at a point of \(\gamma\), its analytic integral trajectory would coincide with a local open arc of \(\gamma\), by ODE uniqueness after parametrizing the curve by that vector field. This contradicts the profile hypothesis. Thus both components vanish on \(\gamma\).

A nontrivial real-analytic scalar on a connected planar chart which vanishes on a \(C^1\) arc must make some subarc analytic. Choose a point of least order \(q\) of the scalar on the arc. A derivative of order \(q-1\) vanishes all along it and has nonzero gradient at an appropriate point attaining that order. Apply the analytic implicit function theorem. Hence both \(v_z,v_\rho\) vanish on the entire meridional chart for each \(w\). Varying \(w\) gives \(x\cdot\nabla v=0\) on an open set, and by analyticity throughout the connected rival exterior. This contradicts the incident wave along \(x=td\), as the scattered radial derivative is \(O(t^{-(N-1)/2})\) while the incident real derivative oscillates with amplitude \(k\). A translation of the axis only changes the phase of this oscillation. The soft proof applies the same scalar observation to \(v\) on each slice, which forces \(v=0\) in a whole box. This proves the inclusion.

For an explicit strictly convex family, enumerate the rationals in \((-2,2)\) without repetitions as \(q_n\). Take the unit sublevel of
\[
 |x|^2+\tfrac1{16}\sum_{n\ge1}2^{-n}|x\cdot e-q_n|^3 .
\]
The origin is inside. The defining function is strongly convex and \(C^2\), so the boundary is compact, regular and bounds a connected-exterior obstacle. Off axis its profile is a graph of \(\rho\) over \(z=x\cdot e\). The third derivative of \(\rho^2=1-z^2-\frac1{16}\sum 2^{-n}|z-q_n|^3\) has unequal one-sided limits at every \(q_n\) in the profile's \(z\)-interval: dominated convergence on difference quotients of the Lipschitz second derivatives gives the jump \(-12\,2^{-n}/16\). No open profile arc is analytic. Any positive dilation is allowed.

**What worked.** A single fixed meridian has two variables irrespective of the ambient dimension. The normal trace supplies the required tangency on that slice even if the incident and rival fields have no rotational symmetry. Proving vanishing on an entire family of slices allows the contradiction at infinity.

**Where it stops.** An arbitrary rival can strictly contain the true body. For a pair of meridionally nowhere-analytic candidates the reverse inclusion follows by exchange. The proof makes no smooth-density claim about this family.

## 2. Quantitative analytic markers without a convex-rival assumption

The estimates and essential-preimage computation of [the planar marker experiment](analytic-markers.md) check out. Here is an all-dimensional extension, including the hard case without an exterior gradient-rank hypothesis. Let \(e\) be an axis and \(\theta=\arccos(\omega\cdot e)\), \(\omega\in S^{N-1}\). Take the same radial formula
\[
 r(\omega)=a-\eta E(\omega),\qquad 
 E(\omega)=\exp\!\left[-\frac{\sigma^2(1+T_m(\omega\cdot e))}
 {\sigma^2(1+T_m(\omega\cdot e))+1-T_m(\omega\cdot e)}\right].
\]
Here \(T_m(\cos\theta)=\cos(m\theta)\), \(m\ge3,\ \sigma\le1/32,\ 0<\eta<a/10\). This analytic expression is single-valued even at the poles. Take \(\eta\) small enough for strict convexity. The marked directions are all \(\theta_j=2\pi j/m\) in \([0,\pi]\), at radius \(R=a-\eta/e_{\rm nat}\), where \(e_{\rm nat}=\exp(1)\). Put
\[
 h=200(a\sigma/m+\eta),\qquad b=h+R(1-\cos(\pi/m)).
\]
For **any** admissible equal-data rival \(K\) and either boundary condition, each marked point is within \(h\) of \(\operatorname{conv}\overline K\), and \(\overline D\subseteq\operatorname{conv}\overline K+\overline B_b\).

Indeed, if a marked \(p\) has distance more than \(h\) from that convex hull, \(B(p,h)\) is in the physical rival exterior. The exterior of the two closed convex bodies \(\overline D,\operatorname{conv}\overline K\) is connected: if they meet their union is star-shaped, and if disjoint, paths can be detoured in their disjoint connected outer collars (or around disjoint convex enlargements). Thus the true wall germ at \(p\) is exposed to the unbounded common exterior. The rival field \(u_K\) and its derivatives extend holomorphically to the complex ball of radius \(h/10\) about \(p\), by the interior Green representation over the real sphere of radius \(h/2\). For \(\|z-p\|<h/10\), the bilinear square \((z-y)\cdot(z-y)\) stays in the open right half-plane for each integration point \(y\); the outgoing radial kernel has a holomorphic branch there in all dimensions.

Fix a meridian azimuth \(w\) near that at \(p\). Write \(\omega(s)=e\cos(\theta_j+2\arctan(s)/m)+w\sin(\theta_j+2\arctan(s)/m)\). At a polar marker all \(w\) are available. By shrinking the azimuthal patch, allow an extra displacement \(<h/20\) from its central marked point. The power-series bounds in the original planar proof give \(\|\omega(s)-\omega(0)\|\le5|s|/m\) on \(|s|\le2\sigma\); the spare margin in \(h/10\) suffices, since \(10a\sigma/m+3\eta+h/20<h/10\) when the azimuthal displacement is chosen strictly smaller if necessary. On \(|s|<\sigma\), \(E(s)=\exp[-\sigma^2/(\sigma^2+s^2)]\) has modulus \(\le1\). Thus the complex wall points are in the available ball. The soft trace extends to zero there. For every \(0<c<e_{\rm nat}^{-1/2}\), the repeated preimages \(s_n\to i\sigma\) of \(c\) in this disk give \(u_K((a-\eta c)\omega(s))=0\) on \(|s|<2\sigma\) by holomorphic uniqueness. Varying \(s,c,w\) over real open sets forces zero on a full sector.

For the hard trace introduce the normal vector field throughout \(r>0\),
\[
V(r,\omega)=\omega-\frac{r-a}{r}\nabla_S\log E(\omega).
\]
On the actual wall, \(\nabla_S r=(r-a)\nabla_S\log E\), so \(V\cdot\nabla u_K=0\) there. This identity is real analytic in physical space away from the origin. In the complex angular coordinate \(s\), \(\nabla_S\log E\) equals the meridional unit vector \(\partial_\theta\omega\) times \(\frac{m}{2}(1+s^2)2\sigma^2s/(\sigma^2+s^2)^2\). Multiply the identity by \(r(\sigma^2+s^2)^2\) to clear its poles. At fixed \(w\) the resulting expression with \(r=a-\eta c\) is holomorphic across \(i\sigma\) for every \(0<c<e_{\rm nat}^{-1/2}\). The same repeated-preimage argument puts its value at zero on the whole sector. Consequently \(V\cdot\nabla u_K=0\) in the connected rival exterior with its origin removed. At infinity along every ray, the incident derivative and outgoing decay then force
\[
 d\cdot(\omega-\nabla_S\log E(\omega))=0\qquad(\omega\in S^{N-1}).
\]
This is impossible. Evaluate at the north pole, where \(\nabla_S\log E=0\), to get \(d\cdot e=0\), then vary \(w\) at the interior stationary latitude \(\theta=\pi/m\) to get \(d\cdot w=0\) in every transverse direction. This works in \(N=2\) too.

Every direction of the unit sphere is within angle \(\pi/m\) of a marked latitude. Hence the convex hull of the marks has support at least \(R\cos(\pi/m)\) in every direction and contains the ball of this radius. Adding \(R(1-\cos(\pi/m))\) therefore covers \(\overline D\). The asserted quantitative hull bound follows. For a convex sound-soft rival \(K\) with \(kb\le j_{0,1}\), the [convex-layer eigenvalue test](range.md) promotes this to \(D\subseteq K\). Exchange for two such candidates, or impose a rival volume no larger than \(|D|\), to obtain equality in any dimension.

**What worked.** Freezing the radial level keeps the hard normal identity holomorphic after its explicit angular denominator is cleared. It forces a first-order equation all the way to infinity, where no plane wave can satisfy it. Passing to the rival's convex hull avoids exposure problems for nonconvex competitors.

**Where it stops.** The hull conclusion alone puts no point in the physical solid of a nonconvex rival. It does not reverse inclusion for a single marked true shape versus an arbitrary larger convex competitor.

## 3. Test a continuation set instead of a rival obstacle

Let \(A\) be a compact set such that the physical field germ at infinity admits analytic continuation along **every real path avoiding \(A\)**, with each continued branch single-valued on every simply connected ball avoiding \(A\). Allow monodromy between different paths. Assume a path from infinity to the local exterior of a marked point can stay outside \(\overline D\cup A\). If the ball \(B(p,h)\) avoids \(A\), its branch obtained along this path gives exactly the extension used in experiment 2, a contradiction. In the hard case the induced first-order identity may be continued back to infinity along the same path, giving it on a physical exterior patch and then in that entire exterior.

In particular if \(A\) is contained in an affine hyperplane \(P\), some marker satisfies \(\operatorname{dist}(p,P)\ge R\cos(\pi/m)\). Choose the side away from \(P\) accordingly. A path exists there outside \(\overline D\), since this marked point has a radially outward supporting ray and one may use a direction simultaneously outward from the supporting plane and away from \(P\). More explicitly choose the marker maximizing the signed separation from \(P\) on the side opposite the center projection onto \(P\); its outward radial ray then increases that separation. If \(h<R\cos(\pi/m)\), the tested ball avoids \(P\), proving that no such \(A\) suffices. The same argument counts necessary singularities when \(A\) is finite: the exterior of \(D\) stays path connected after deleting finitely many points, so every disjoint open ball \(B(p,h)\) (using a slightly larger radius in the event of a tangency) must contain a singularity in its closure.

Thus an analytic marked oval with \(h<R\cos(\pi/m)\) cannot share the pattern of any disk or ellipse in the plane, under either boundary condition at any frequency: the respective continuations are supported at the center or the two foci, lying on a line. The same implication applies in three dimensions whenever the continued germ of the comparison obstacle has branch locus in a plane, as for the spheroids treated in the separate experiment. This comparison needs neither a size nor a volume bound on the rival model.

**What worked.** The test applies to branches reachable from the physical germ even when the rival encloses the true body and the original measurement on their common exterior cannot reach the true wall directly.

**Where it stops.** An arbitrary \(C^2\) obstacle can have a three-dimensional continuation support. Avoiding a hyperplane-sized continuation set is not a test against every such rival.

## 4. Mark a prescribed nonsymmetric convex surface

Let \(r_0(\omega)>0\) be the real-analytic polar profile of any fixed strictly convex body with strictly positive principal curvatures, with origin in its interior. Replace \(a-\eta E(\omega)\) by \(r_0(\omega)-\eta E(\omega)\). For every fixed \(k\), finite derivative order \(s\), and positive perturbation tolerance, there exist \(m,\sigma,\eta\) that change the profile by less than that tolerance in \(C^s\), preserve strict convexity, and produce a sound-soft obstacle distinguished from **all convex competitors of at most its volume** by one prescribed wave. If the original volume is to be retained exactly, first apply a constant factor close to one to the perturbed profile; the proof allows a strict margin in all width inequalities. Thus the construction applies in every dimension, without imposing any reflectional or rotational symmetry on the new obstacles.

Here are quantitative choices up to constants that depend only on \(r_0\). Its analytic extension and its first derivatives are uniformly bounded on some fixed complex neighborhood of the real sphere, by applying analytic charts on finitely many patches. Along every marked meridian, \(r_0(\omega(s))\omega(s)\) is therefore within \(C(r_0)\sigma/m\) of the corresponding vertex for \(|s|\le2\sigma\), once \(\sigma\) is sufficiently small. Repeating experiment 2 gives distance from every marked point to every rival convex hull at most \(h_0=C'(r_0)(\sigma/m+\eta)\); in the soft case vary the frozen value and azimuth in an open interval exactly as before. In the hard case replace the factor \((r-a)\nabla_S\log E\) by
\[
\nabla_S r_0+(r-r_0)\nabla_S\log E .
\]
It equals \(\nabla_S(r_0-\eta E)\) on the wall. All analytic continuations of the base profile needed in the local proof stay in the above fixed neighborhood. At infinity the additional bounded term divided by \(r\) disappears, so the same contradiction holds. This gives quantitative hard hull detection as well.

Every point on the new wall lies within \(h_0+C''(r_0)\pi/m+2\eta\) of the convex hull of an equal-data rival: take a nearest marked latitude on the same meridian, use the bounded derivative of \(r_0(\omega)\omega\), and use \(0<E\le1\) on the real sphere. By convexity the same holds throughout the body. Choose \(m\) large and then \(\sigma,\eta>0\) sufficiently small that this width is strictly less than \(j_{0,1}/k\). Keeping \(m,\sigma\) fixed, any further decrease of \(\eta\) preserves the inequality and brings the perturbation as close to the profile in every fixed finite derivative norm as desired. Strictly positive curvature is stable in \(C^2\), so ensure the required smallness also in that norm. The convex-layer theorem and one-sided volume bound give the asserted uniqueness.

**What worked.** The essential angular singularity survives an arbitrarily small analytic amplitude on an arbitrary analytic background. Meridian sampling now uses a Lipschitz bound rather than requiring a regular circumscribed polygon.

**Where it stops.** The construction perturbs the prescribed shape. It does not prove that the unperturbed analytic body is identified under the same hypotheses, even in the limit of vanishing amplitude.
