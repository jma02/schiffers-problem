# A high-frequency buried convex rival must meet the backward reflected chords

Let smooth strictly convex sound-soft hosts \(D_j\) converge in smooth boundary charts to a filled smooth strictly convex body \(D\) of positive principal curvatures. Sizes are in host units. Let \(K_j\subset D_j\) be arbitrary compact convex sound-soft solids with their usual admissible walls. Their inradii, curvatures and normalized size ratios are unrestricted. Suppose their full complex far fields equal those of \(D_j\) for one prescribed plane at \(k_j\to\infty,\ d_j\to d\); the directions may all be the same. After a subsequence \(K_j\to K\subset D\) in Hausdorff distance. Lower-dimensional limits are initially allowed.

For every \(x\in\partial D\) with outer normal \(\nu\) and \(d\cdot\nu<0\), set
\[
      r_x=d-2(d\cdot\nu)\nu,\qquad
      C_x=D\cap\{x-t r_x:t\ge0\}.
\]
Then \(K\cap C_x\ne\varnothing\). For every grazing point \(d\cdot\nu=0\), the point \(x\) itself belongs to \(K\). At grazing the incident and reflected tangent rays agree; strict convexity leaves only their point of contact in \(D\). This statement includes every illuminated point, with no assumption on the incident angle at a neighboring grazing point.

## A zero wall tested by a source cutoff, without an inradius

We give the more general local test. Suppose the possibly crossing convex rivals \(K_j\) lie in a fixed ball and converge to \(K\). For \(x\in\partial D\setminus K\), one of
\[
            \{x-t d:t\ge0\},\qquad
            \{x-t r_x:t\ge0\}                                   \tag{1}
\]
must meet \(K\). For buried rivals and \(d\cdot\nu<0\) the first ray lies strictly outside the supporting plane for \(t>0\); the second is the asserted chord. If \(x\in K\), the chord conclusion already holds at its endpoint.

Assume both closed rays miss the compact set \(K\). Choose a fixed compact neighborhood \(N\) of \(K\) sufficiently small to miss the rays and to have positive distance from \(x\). For source points \(y\in N\), the tangent projection at \(x\) of
\[
                       (x-y)/|x-y|-d
\]
is uniformly different from zero. Indeed the only unit vectors whose tangent projection equals that of \(d\) are \(d\) and \(r_x\), including their coincidence at grazing. The same lower bound, with a possibly smaller constant, persists throughout a fixed small smooth wall patch \(x_j(t)\) on each host, with \(d_j\) and its actual tangent spaces, by compactness and smooth convergence. This is a bound on the *norm* of the tangential gradient; one choice of tangent direction for every \(y\) is unnecessary.

Write \(U_j=e^{ik_jd_j\cdot x}+w_j\) for the rival's native total. With all rivals in a fixed ball, the star-shaped outgoing multiplier gives \(\|w_j\|_{L^2_{\rm loc}}+k_j^{-1}\|\nabla w_j\|_{L^2_{\rm loc}}\le C\) on every fixed ball intersected with their fluid. To obtain it, subtract from the total an incident wave with a fixed cutoff equal to zero near the containing ball and one at infinity. The outgoing field has homogeneous Dirichlet wall trace and compact forcing of size \(O(k_j)\). Center the radial Morawetz multiplier at any point of \(K_j^\circ\); its boundary term uses only \((y-c_j)\cdot\nu_{K_j}\ge0\), and its enclosing radius is uniformly bounded. No positive lower bound for that support height, or boundary pressure estimate, is used. The constant-coefficient calculation works in all \(n\ge2\). [All-dimensional radius-only multiplier](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/convex-silhouettes-without-curvature-bounds.md) · [Graham, Pembery and Spence, Theorem 2.5 in two and three dimensions](https://arxiv.org/abs/1801.08095)

Choose a smooth cutoff \(\eta=0\) on a smaller neighborhood of \(K\) containing \(K_j\) eventually and \(\eta=1\) outside \(N\). Extend \(\eta w_j\) by zero there. It solves the free outgoing problem with compact volume source \((\Delta+k_j^2)(\eta w_j)=[\Delta,\eta]w_j\) supported in \(N\). Its \(L^1\) norm is \(O(k_j)\) by the preceding estimate and fixed support. Thus \(w_j\) on the testing patch is a signed outgoing free-volume potential with that source.

Equality of the columns implies \(U_j=0\) on this host patch. For nested obstacles this follows at once from Rellich uniqueness outside the host and the Dirichlet trace there. For crossing convex bodies, at every host point outside \(K_j\) one can approach from the unbounded joint exterior: the complement of two convex solids is connected (if they overlap their union is star-shaped, and disjoint convex bodies do not separate space). Take a nonnegative smooth compactly supported bump of mass one in the patch coordinates. Integrate the vanishing trace against this bump times \(e^{-ik_j d_j\cdot x_j(t)}\), using coordinate measure. The incident contribution is one. For the outgoing potential the phase is \(\phi(t,y)=|x_j(t)-y|-d_j\cdot x_j(t)\). Its gradient is bounded away from zero as above, uniformly in \(y\in N\). Separations are in a fixed compact subinterval of \((0,\infty)\); the amplitude \(e^{-ik_j R}\Phi_{k_j}^+(R)\) and each fixed number of its spatial derivatives are \(O(k_j^{(n-3)/2})\) by the differentiated fixed-order Hankel expansion (in dimension three this factor is constant). Integrate repeatedly by parts with \(\nabla_t\phi\cdot\nabla_t/(ik_j|\nabla_t\phi|^2)\), using the uniform smooth host charts. The tested kernel is \(O(k_j^{(n-3)/2-N_0})\) for any fixed chosen number \(N_0\) of integrations. The \(O(k_j)\) source cannot cancel one. This proves (1). The cutoff method is essential for very thin convex rivals, since their surface \(L^2\) conormal need not obey the bound obtained from a fixed inball. [Separated boundary-patch test and Hankel estimates](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/scale-and-placement-free-preset-waves.md)

## No collapsing scale, needle, or plate in a near-ellipsoid burial

Let the limit ellipsoid be \(D=\{(x-c)^TQ(x-c)\le1\}\) with \(Q\) real positive definite. The grazing points lie in \(\Pi=\{(Qd)\cdot(x-c)=0\}\). Their convex hull is the whole central elliptic section \(D\cap\Pi\), hence this section lies in \(K\). This alone would permit a planar plate in ambient three-space. To rule one out, put \(u=Qd/|Qd|\). On any normal semicircle from \(-d\) to a unit normal perpendicular to \(d\), the function
\[
                u\cdot(-r_x)=-u\cdot d+2(d\cdot\nu)(u\cdot\nu)
\]
starts positive and ends negative. At an intermediate illuminated normal it is zero. The chord then has constant \(u\cdot(x-c)<0\), since the ellipsoid's support point at normal \(\nu\) is \(c+Q^{-1}\nu/(\nu^TQ^{-1}\nu)^{1/2}\). At such a normal
\[
 |d\cdot\nu|\ge (u\cdot d)/2,\qquad
 -u\cdot(x-c)=\frac{|d\cdot\nu|}{|Qd|(\nu^TQ^{-1}\nu)^{1/2}}>0.
\]
Thus the limit has both the full central section and a point a fixed distance from its plane. Their convex hull contains a full-dimensional ball of radius bounded below in terms only of the semiaxes. Indeed the section contains a centered disk of radius equal to the shortest semiaxis, the point and entire section lie in the enclosing longest-semiaxis ball, and the displayed depth admits a uniform lower bound in these same parameters. The volume of this cone is bounded below; its inradius is bounded below as well, by compactness of such cone vertices and base disks, or by taking an interior ball in a fixed-height slice. The bounds hold uniformly on compact nondegenerate semiaxis families and all prescribed \(d\). A smaller fixed-radius inball consequently persists in the approximating convex rivals by convergence of support functions.

For the unit ball, write \(e\perp d,\ |e|=1\). The point \(x=-\sin\alpha\,d+\cos\alpha\,e\) has other chord endpoint \(y=-\sin(3\alpha)d+\cos(3\alpha)e\). For each \(0\le\beta\le\pi/2\), take \(\alpha=\beta/2\). Both chord endpoints have dot product \(\cos(\beta/2)\) with \(v=-\sin\beta\,d+\cos\beta\,e\), so \(h_K(v)\ge\cos(\beta/2)\). On the downstream hemisphere the central unit disk gives \(h_K(v)\ge|\operatorname{proj}_{d^\perp}v|\). In particular \(K\) contains the whole upstream half-ball \(\{|x|\le1/\sqrt2,\ x\cdot d\le0\}\), by support comparison in every direction. It contains the ball of radius \(1/(2\sqrt2)\) centered at \(-d/(2\sqrt2)\). This inball bound is sharp for the ray test alone: the truncated slab \(B_1\cap\{-1/\sqrt2\le x\cdot d\le0\}\) hits every tested chord and has exactly this maximal inradius. For \(\alpha\le\pi/4\) the illuminated endpoint is already in the slab. For \(\alpha>\pi/4\) its other endpoint has \(d\)-coordinate \(-\sin(3\alpha)\ge-1/\sqrt2\), so the chord crosses the slab. The backward incoming ray from each shadow-side point reaches the central disk as well.

**What worked.** The smoothness required for tangential integrations by parts belongs entirely to the known host. Convexity of the buried rival supplies a radius-only volume-source bound even when its height above an interior supporting ball degenerates. A single prescribed plane then forces full-dimensional material, including a fixed normalized inball, inside a buried convex rival along every putative high-frequency matching sequence near an ellipsoid. Bounded host frequencies are covered by the existing near-ellipsoid theorem against arbitrary convex rivals. [Bounded-band theorem](ellipsoid-convex-piece-rivals.md)

**Where it stops.** A full-dimensional limit touching the silhouette can still pass the chord requirements, as the truncated slab illustrates. Controlling the limiting inradius does not control higher derivatives or curvature of the approximating rival, so the compact-smooth-template high-frequency theorem cannot yet be applied to it. For crossing rivals formula (1) remains valid if the radii are bounded in host units; its nested geometric reduction uses \(K\subset D\).
