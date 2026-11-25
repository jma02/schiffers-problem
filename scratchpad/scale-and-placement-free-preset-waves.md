# Preset plane waves for obstacles of unrestricted size and position

Let \(n\ge2\). Take a compact family \(\mathcal T\) of smooth strictly star-shaped solid templates, in the smooth boundary topology, with each limit also a solid of this class. The star center can depend on the template. The catalogue consists of the distinct physical sets

\[
              a+sQT,\qquad T\in\mathcal T,\quad a\in\mathbb R^n,
              \quad s>0,\quad Q\in O(n).
\]

The data are the full complex sound-soft far fields, at one known positive wavenumber \(k\), for separately prescribed unit plane-wave incidences. Distinguishing physical sets allows a symmetric set to have more than one parameter representation.

1. If the templates are convex and have positive principal curvatures, there is a finite integer \(M(\mathcal T)\) such that **every \(M\) distinct directions** distinguish the entire catalogue at every \(k>0\). In fact, there is \(A(\mathcal T)<\infty\) such that **each individual direction** distinguishes every distinct pair \(D_1,D_2\) with \(k\max_i\operatorname{diam}D_i\ge A\).
2. For the full strictly star-shaped class above, there is \(\rho(\mathcal T)>0\) such that **every finite angular \(\rho\)-net** distinguishes the entire catalogue at every \(k>0\). At sufficiently disparate physical sizes all individual directions already work when the larger electrical diameter is sufficiently large.

Both constants are existential. The bounds are for all translates, rotations and positive dilates simultaneously. The second assertion uses the [local zero-free collar on a strictly exposed curved cap](zero-free-cap-on-a-nonconvex-obstacle.md). The bounded-band step uses [Stefanov and Uhlmann, proof of Proposition 1](https://www.math.purdue.edu/~stefanop/publications/obst.pdf).

## Normalize the geometry before taking a frequency limit

Center templates, for example by their solid centroids, and normalize each by its diameter. This preserves compactness, and its similarity catalogue stays the same. The normalized templates lie in the closed unit ball, since each centroid belongs to the convex hull. Their individual strict star centers persist on neighborhoods in smooth charts, so finitely many neighborhoods give uniform multiplier constants.

In a pair let \(S=\max_i\operatorname{diam} D_i\). Translate by the centroid of the larger member and divide coordinates by \(S\), retaining the lab axes. The data equality is preserved, up to the same nonzero incident and far-field phase factors and the same scale factor on both members. The new frequency is \(K=kS\). The larger solid \(D\) has unit diameter. The smaller solid \(B\) has diameter \(r\in(0,1]\) and centroid \(b\).

If \(|b|>2\), the closed unit ball containing \(D\) and the closed radius-\(r\) ball containing \(B\) are disjoint. The common exterior is connected. Indeed, a point inside either containing ball and outside its solid can follow a path in that solid's connected exterior to its first exit from the ball. It can then reach infinity outside both balls. A match would glue the two scattered fields, equal in the common exterior by Rellich's lemma, into an entire outgoing Helmholtz solution. Such a solution vanishes, in conflict with the unit-modulus incident trace on each wall. Thus a match requires \(|b|\le2\). Both solids then lie in the fixed ball \(B_4(0)\). The choice \(4\) just gives slack.

For bounded \(K\le H\), any \(1+N_{B_4}^{D}(H^2)\) distinct directions distinguish every such pair. Here the count includes multiplicity and the endpoint. For a distinct pair take a fixed nonempty discrepancy component in the filled union outside one solid. Under a match, the total for that solid restricts to a Dirichlet eigenfunction there, also for a rough component by the Stefanov–Uhlmann trace argument. Any complex linear relation between the restrictions extends to the full connected exterior of the solid. The incident sum would then be outgoing, while its mean squared modulus on expanding balls tends to the sum of the squared coefficients. Thus all coefficients vanish. Zero extension and the Dirichlet min–max principle bound the multiplicity by the ball count. No common star center is used for this pair.

## A collapsed template still has a polynomial layer bound

Suppose for contradiction that \(K_j\to\infty\), \(r_j\to0\) and one direction \(d_j\) gives a match. Extract \(D_j\to D_*\) smoothly, \(d_j\to d_*\), and \(b_j\to b_*\). The small solids converge as compact sets to \(\{b_*\}\). In the larger obstacle's length units, choose a strict star center \(c_j\) of \(B_j\) with \((y-c_j)\cdot\nu\ge c r_j\) on its wall. Compactness of the normalized templates gives this choice and \(|\partial B_j|\le C r_j^{n-1}\). Subtract from the total a plane wave cut off to equal zero on \(B_4\) and one outside \(B_6\). The resulting outgoing Dirichlet solution agrees with the total near the wall and has forcing of norm \(O(K_j)\). The radial Morawetz identity centered at \(c_j\), with a fixed radius enclosing the forcing, bounds the local energy norm of \((\nabla u,K_j u)\) by \(C K_j\). Retaining the nonnegative boundary term on the energy side of that same identity then gives

\[
 \int_{\partial B_j} ((y-c_j)\cdot\nu)|q_{B_j}|^2\,dS\le C K_j^2,
 \qquad \|q_{B_j}\|_1\le C K_j r_j^{(n-2)/2}\le C K_j .
\]

The second inequality is Cauchy–Schwarz with the surface area bound. The constants are uniform even along sequences with \(K_jr_j\downarrow0\). For comparable templates the same estimate gives \(\|q\|_2=O(K_j)\), as needed for the curved-cap argument below. [Radial multiplier identity in every dimension](convex-silhouettes-without-curvature-bounds.md) · [Spence, wavenumber-explicit exterior estimates](https://people.bath.ac.uk/eas25/Sp13.pdf)

Choose a unit \(e\perp d_*\). Write \(h_D(e)=\max_{x\in D}e\cdot x\). For at least one sign of \(e\), \(h_{D_*}(e)-e\cdot b_*\) is positive, since the two differences sum to the strictly positive width of \(D_*\). Use that sign, and choose a support point of \(D_*\) with normal \(e\). On a small patch about it use a graph \(z(u)\) over \(e^\perp\), with first coordinate tangent to \(d_*\) at the support point. The supports and smoothly converging graph charts give a fixed gap from \(b_*\). A smaller graph is accessible from infinity above the two solids. The positive \(e\)-ray first clears the local graph and then exceeds the support height, while it stays separated from \(B_j\). For a nonnegative smooth compactly supported bump \(f\) of integral one, a match would imply

\[
 1=\int_{\partial B_j} q_{B_j}(y)\int f(u)
 \Phi^+_{K_j}(|z_j(u)-y|) e^{-iK_jd_j\cdot z_j(u)}\,du\,dS_y .
\]

Here and below an immaterial simultaneous choice of layer and conormal signs can be made. At the center of the limiting chart, \(v=(z-b_*)/|z-b_*|\) has \(v\cdot e>0\), so \((v-d_*)\cdot d_*<0\). On the smaller chart the first derivative of \(|z_j(u)-y|-d_j\cdot z_j(u)\) is therefore bounded away from zero uniformly for \(y\in\partial B_j\). At these compact separated distances the outgoing kernel with its exponential removed is \(O(K_j^{(n-3)/2})\) in any fixed radial derivative norm. Integration by parts \(N\) times bounds the right side by \(C_N(1+K_j)K_j^{(n-3)/2-N}\), a contradiction. This proof uses no derivatives of the collapsing wall. Equivalently, some \(r_0>0,H_0<\infty\) exclude all one-wave matches with \(r\le r_0\) and \(K\ge H_0\). [Transverse wall test and uniform accessibility](transverse-support-gap-for-fixed-enclosures.md)

## Comparable convex templates

When \(r\ge r_0\), both normalized solids range over compact families of smooth positively curved convex obstacles. The [common grazing support proof](zero-free-cap-on-a-nonconvex-obstacle.md) directly gives a uniform high-frequency threshold for every direction in every dimension. The alternative argument below uses reflection on the upstream side.

For \(r\ge r_0\), both normalized solids range over compact smooth families of positively curved convex walls. Only bounded reflected-ray lengths are required here. The following version of the [reflected-ray support estimate](../Schiffer_Ansh/scratchpad/reflected-ray-audit.md) explains the needed uniformity.

For a smoothly converging such family \(C_j\), unit \(d_j\to d_*\), \(K_j\to\infty\), fix \(\eta>0\) and \(L<\infty\). On its illuminated cap write \(\beta=-d_j\cdot\nu(y)\), \(v=d_j+2\beta\nu(y)\). For all sufficiently large \(j\),

\[
          |u^s_{C_j}(y+tv)|<1,\qquad
               \beta\ge\eta,\quad 0<t\le L.
\]

To see the uniformity, suppose it fails and take converging feet, directions and lengths. At a positive limiting length the only outgoing ray from the boundary phase \(d_*\cdot y\) reaching the point is the ray from its limiting foot. Indeed, rays from shadow and glancing inputs travel in direction \(d_*\), and the whole backward incident line segment to infinity misses the convex solid by the supporting plane at the foot. A second illuminated reflection would give two strict minima over the solid of the convex function \(d_*\cdot y+|x-y|\). At a reflected point the gradient is a strictly inward normal, giving the strict minimum by strict support. For zero limiting length a sufficiently short collar of the limiting foot is inaccessible from every disjoint closed boundary footprint along outgoing rays, by convexity and strict support.

For the analytic step use the exterior convex Dirichlet Poisson parametrix on the datum \(-e^{iK_j d_j\cdot y}\). The hyperbolic part propagates along the outgoing lift of the tangential boundary covector. At glancing its wavefront relation still lies on outgoing tangent rays. Lemma C.25 gives the diffractive relation and Lemma C.27 the outgoing free continuation of the boundary parametrix. Thus on these compact ray neighborhoods all other inputs contribute \(O(K_j^{-N})\) in each fixed derivative norm for any prescribed \(N\). The retained hyperbolic solution has eikonal \(\psi(y+tv)=d_j\cdot y+t\), and leading modulated amplitude

\[
    -B_j(y,t)=-\det(I+tT_j(y))^{-1/2},\qquad
    T_j=(D_y v)(P_{v^\perp}D_y y)^{-1}.
\]

In orthonormal transverse coordinates, \((P_{v^\perp}D_y y)^T D_y v=2\beta\,\mathrm{II}_j\) is positive definite, so no focal point occurs. The assumed compactness keeps the transverse eigenvalues bounded below on this cap. Transport to one higher order, followed by a sufficiently accurate parametrix remainder, yields \(e^{-iK_j\psi}u^s=-B_j+O_{C^1}(K_j^{-1})\). At positive limiting length the leading modulus is strictly below one. At zero limiting length the exact Dirichlet condition sets the modulated remainder to zero at the wall. Its value is consequently \(O(t/K_j)\), whereas \(1-B_j\ge ct\) there.

The published Poisson statements are for one geometry. To apply their constructions along the sequence, interpolate a rapidly converging subsequence of the support functions and directions by a smooth compact parameter: take the first \(j\) derivative errors at most \(2^{-j^2}\), use disjoint bumps of width comparable to \(2^{-j}\), and interpolate support functions convexly. Normalize interpolated directions to the sphere. Boundary normal charts and the diffractive fold stay uniformly nondegenerate. The local normal form is constructed by smooth preparation and transport ordinary differential equations, with the extra parameter passive. The Airy symbols are the same model symbols. For each required finite remainder order one uses the corresponding finite coefficient and derivative bounds on compact charts. The discarded base/covector sets have positive separation from the outgoing relation, and free propagation takes place for a bounded distance. The smoothing boundary correction in Lemma C.27 is uniformly smaller than one in operator norm at small semiclassical parameter. This supplies the sequential uniformity without any condition relating the rate of shape convergence to the wave period. [Galkowski, Appendix C, especially Lemmas C.25 and C.27](https://www.homepages.ucl.ac.uk/~ucahalk/ScatteringByThinBarriers.pdf) · [Detailed collar and parameter argument](zero-free-cap-on-a-nonconvex-obstacle.md)

Now take \(e=-d_j\). For any point \(x\) on or beyond the upstream support plane of a convex \(C_j\), other than its unique support point, minimize \(d_j\cdot y+|x-y|\) on \(C_j\). The minimum gives a reflected ray \(x=y+tv\), since the backward incident half-line from \(x\) misses \(C_j\). Moreover \(e\cdot v>0\), as \(e\cdot x\ge h_{C_j}(e)\) and a ray starting at the support point has \(e\cdot v=1\). Hence \(2\beta>1\). If such a point belongs to the rival, take the last point of the rival on that same ray. It remains in the fixed containing ball, so its distance to the ray foot is bounded, for example by \(8\). Its exterior side along the ray is common fluid connected to infinity. Exterior equality would force a zero of the total at that last point, contradicting the ray estimate.

Therefore any matching rival must have upstream support height at most \(h_{C_j}(e)\), and in the equality case its only possible point on the plane is the support point of \(C_j\). Apply this to both members. Heights must agree, and the support point is a same-sided accessible tangency. The [contact and propagation argument](../Schiffer_Ansh/scratchpad/contact-audit.md) identifies the connected walls. Together with the collapse exclusion this rules out every sequence of distinct matches with \(K_j\to\infty\), proving the asserted convex threshold. The bounded-band count then gives \(M\).

## Comparable nonconvex templates

For \(r\ge r_0\), take the compact product of possible normalized pairs, including coincident limits. At every pair there is an open neighborhood of pairs, an open set of incident directions, and a finite threshold such that each of those directions separates every distinct pair in the neighborhood above the threshold.

If the limiting hulls differ, choose a normal of strict support gap and choose a direction perpendicular to that normal. Use the transverse test above with the entire source wall in place of the point limit. The uniform normalized conormal bound and strict gap keep the test valid nearby.

If the limiting hulls coincide, choose a strictly exposed positively curved patch of one smooth wall. For example, take its farthest point \(p\) from a point \(c\) in its interior. The entire solid lies in the closed ball \(\overline B(c,|p-c|)\). Its tangent plane at \(p\) touches this ball only at \(p\), and at contact the outward principal curvatures of the wall are at least \(1/|p-c|\). Normals near this one have unique exposed points varying smoothly. The other limiting solid has the same hull, so it attains those very points and its smooth wall coincides on an open subpatch. Choose a direction strictly illuminating the patch.

For sequences tending to this limiting pair and direction, the exterior zero-free collar theorem gives a common positive depth on a smaller patch of each wall, since the individual normalized conormal bounds are uniform. In graph coordinates the two actual walls converge locally to the same graph. Wherever their heights differ on a still smaller patch, the higher wall lies in the lower wall's zero-free collar. Its upper side reaches infinity, first vertically through the local chart, then beyond the common supporting height range. Smooth closeness and strict exposure on the limiting patch ensure this escape for both moving walls. A match would give a zero there. The two actual walls must therefore share the whole patch exactly. Accessible contact then identifies their connected components. This reasoning also applies when both limiting solids coincide. It uses only their local common graph and is valid if their individual star centers differ. [Zero-free collar theorem](zero-free-cap-on-a-nonconvex-obstacle.md) · [Contact propagation](../Schiffer_Ansh/scratchpad/contact-audit.md)

The sequential exclusions imply the claimed open neighborhoods, by taking neighborhoods shrinking to the selected pair and direction and thresholds tending to infinity if they failed. Finitely many pair neighborhoods cover the compact product. Take a common upper threshold and an angular mesh fine enough to hit each accompanying open set of directions. The collapse result covers the remaining scale ratios for every direction. Finally reduce the mesh so that every net has at least the bounded-band ball count plus one distinct points, for example by requiring it to meet that many disjoint caps. This proves the all-frequency net result.

For a single prescribed limiting direction at a nonconvex pair, its transverse projections can coincide and its upstream transverse support point can be shared only tangentially to that incident direction. The fixed-pair contact theorem applies to an actual match, while the limiting pair of a sequence at diverging frequency need not match at any finite frequency. The net proof chooses an illuminated direction where the collar argument applies. It leaves the corresponding arbitrary-clustered-directions statement for general nonconvex strictly star-shaped templates unresolved.
