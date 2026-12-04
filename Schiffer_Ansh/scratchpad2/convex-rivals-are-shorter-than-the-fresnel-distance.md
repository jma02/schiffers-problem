# A convex competitor cannot reach a positive fraction of the Fresnel distance

Let smooth strictly positively curved sound-soft hosts converge in smooth boundary charts to a smooth strictly positively curved body in fixed host units, in dimension \(n\ge2\). Let \(k_j\to\infty\) and prescribe one arbitrary traveling plane at each \(j\). If admissible compact convex rivals \(K_j\) have exactly the same full complex column as the respective hosts, their maximum host-centered radius satisfies
\[
                    L_j=o(k_j).
\]
The rival family needs no curvature, diameter or inradius bound. In dimensional units with host radius \(R_j\) in a smoothly compact normalized family, the conclusion is \(L_j^{\rm phys}=o(k_j^{\rm phys}R_j^2)\) as \(k_j^{\rm phys}R_j\to\infty\). It improves the radius bound \(O(k_j)\) and complements the limiting downstream cylinder already forced on every escaping sequence. It applies to all the smooth centrally normalized hosts just described, including nonspherical projected silhouettes. [Local geometric constraints and preliminary radius bound](unbounded-convex-rivals-and-the-incident-shadow.md)

For a fixed planar host and prescribed direction, John already proves the stronger \(O(\sqrt{k})\) radius bound for **every** admissible rival, including disconnected rivals, and \(O(k^{2/3})\) for individual exterior zeros. The following transverse mass argument gives a higher-dimensional conclusion in which the silhouette can be any smooth strictly curved projection and the rival is convex. [Planar Fresnel confinement](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/fresnel-confinement-of-planar-rivals.md)

## The physical field at Fresnel distances

Rotate along a subsequence so the incident direction is \(d=e_n\) throughout. Write \(x=(b,z)\), \(b\in\mathbb R^m\), \(m=n-1\), let \(P\) be the transverse orthogonal projection of the limiting host, and let \(U_j\) be the true total field. Uniformly for \((b,\tau)\) in compact subsets of \(\mathbb R^m\times(0,\infty)\),
\[
 e^{-ik_j^2\tau}U_j(b,k_j\tau)\longrightarrow V(b,\tau)
 =1-(2\pi i\tau)^{-m/2}\int_P
                  e^{i|b-y|^2/(2\tau)}\,dy .                 \tag{1}
\]
Use the principal branch of the power. Also if \(a\le z_j/k_j\le A\) with \(a>0\) and \(|b_j|\to\infty\), then \(|U_j(b_j,z_j)|\to1\). This second assertion includes transversely unbounded points in cones shrinking to the forward ray.

Here are details of both estimates. With normal pointing from the material to the fluid, let \(q_j=\partial_\nu U_j\). The normalized pressure obeys
\[
    k_j^{-1}e^{-ik_jd\cdot y}q_j(y)
                =2i\min(d\cdot\nu_j(y),0)+o_{L^1(\partial D_j)}(1).
                                                               \tag{2}
\]
Away from a fixed grazing strip this is the illuminated Dirichlet reflection expansion and the rapidly decreasing deep-shadow pressure. On the strip use the uniform \(L^2\) bound on the normalized pressure and Cauchy–Schwarz. The bound follows from the star-center Morawetz boundary term, since the smoothly varying hosts contain a common interior ball and hence have a strictly positive support height relative to its center. Subtract a cut-off plane which is zero near the hosts and equals the incident plane far away to use the outgoing estimate with fixed-support \(O(k_j)\) forcing. The area of the strip tends to zero uniformly with its angular width by the uniformly nonsingular Gauss maps. This gives (2) by taking the limits in that order. [Convex wall asymptotics](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/simplex-illuminations-for-a-positively-curved-wall.md) · [Uniformity under smooth variation](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/one-prescribed-wave-near-any-ellipsoid.md)

Use the scattering representation \(U_j=e^{ik_j z}-\int_{\partial D_j}G_{k_j}(x-y)q_j(y)\,dS_y\) with the outgoing fundamental solution of \(-\Delta-k_j^2\). At \(r=|x|\ge ak_j\), \(N=x/r\), its leading factor at bounded \(y\) is
\[
 \frac{i}{2}(2\pi i)^{-m/2}k_j^{(m-2)/2}r^{-m/2}
 e^{ik_j r-ik_j N\cdot y+i(k_j/(2r))(|y|^2-(N\cdot y)^2)} .
\]
The relative error is uniformly \(O(1/r+k_j/r^2+(k_jr)^{-1})\) by the Hankel expansion and Taylor's formula for the distance. After multiplication by \(k_j\) the absolute prefactor is bounded throughout this region, so both this error and the \(L^1\) error of (2) contribute \(o(1)\). For bounded \(b\) at \(z=k_j\tau\), one may expand the distance directly as \(z-y_n+|b-y_\perp|^2/(2z)+O(z^{-2})\). The illuminated surface density \(-(d\cdot\nu_j)dS\) projects to Lebesgue measure on the transverse projection \(P_j\), since every interior projected point has one front intersection. The indicators of \(P_j\) converge in \(L^1\) to that of \(P\). Multiplying the displayed kernel by the pressure and the single-layer sign yields exactly (1).

For unbounded transverse observations, if \(r/k_j\to\infty\) the absolute prefactor after multiplication by \(k_j\) already tends to zero. Otherwise \(ak_j\le r\le Ck_j\), and the pressure's remaining linear frequency \(k_j|d-N|\ge k_j|b_j|/r\) tends to infinity. The quadratic phase factor in the displayed kernel is bounded with all fixed derivatives in the host charts. The Fourier integral over the host of the density \(\min(d\cdot\nu_j,0)\) times this smooth factor tends to zero uniformly in the unit direction of the linear frequency. To check this, smoothly approximate the minimum uniformly, then apply stationary phase to the linear height function on the positively curved surface. Each of its two critical points has a uniformly nondegenerate chart Hessian; finitely many complementary patches use integration by parts. Compact smooth convergence makes the estimates uniform at each fixed approximation accuracy. This proves the second assertion.

## Zero-wall flux on the limiting cap

Suppose \(L_j/k_j\) stays bounded away from zero along a subsequence. The preceding local geometric result gives \(L_j\le Ck_j\), all escaping material directions tend to \(+d\), and every local rival limit contains the grazing rim together with all its translates by positive multiples of \(d\). In particular, at a fixed bounded height some fixed transverse disk of positive radius lies inside the rivals for large \(j\), after decreasing its radius. Indeed choose \(m+1\) grazing points whose projections span a transverse simplex, translate them vertically to two common heights above all their heights, and use convexity. A smaller open cylinder in the resulting prism persists by approximating its finitely many vertices by actual rival material. Use a bounded transverse translation if its central point is off the incident axis. [Rim and recession proof](unbounded-convex-rivals-and-the-incident-shadow.md)

In the coordinates \((b,\tau)=(b,z/k_j)\), the rivals therefore reach heights \(\tau\ge c>0\) while containing a transverse disk of fixed radius at heights tending to zero. All their sections at any \(a\le\tau\le C\), \(a>0\), are uniformly bounded transversely. Otherwise maximize the transverse norm on an offending slice. A maximizing point is on the rival boundary, exterior to the bounded host, and the matching column gives \(U_j=0\) there. This contradicts the unbounded-transverse observation estimate. Exterior equality reaches these wall points: the complement of two compact convex bodies in \(\mathbb R^n\), \(n\ge2\), has no bounded component.

Clip the rescaled rivals to \(\tau\ge a\) with \(0<a<c/4\). Their bounded convex sets have a compact Hausdorff limit \(B\) along a subsequence. The convex hull of the disk at height tending to zero and a bounded transverse point at height at least \(c\) supplies a cone of positive cross-section at intermediate heights. In particular \(B\) has interior and a slice with interior at \(\tau_0=c/2\). Every boundary point of \(B\) strictly above \(a\) is a limit of actual rival boundary points: for full-dimensional convex Hausdorff convergence, inner compact subsets persist and each exterior point stays outside, so a segment crossing the limiting wall gives nearby boundary points. Clipping creates a face only at \(a\). Uniform convergence (1) and the native zero condition now give \(V=0\) on all of \(\partial B\cap\{\tau>a\}\).

The smooth field in (1) solves \(2i\partial_\tau V+\Delta_b V=0\). Consequently
\[
        \partial_\tau |V|^2+\operatorname{div}_b
                 \operatorname{Im}(\overline V\nabla_bV)=0 .
\]
Integrate over the bounded convex cap \(B\cap\{\tau>\tau_0\}\). On its native sides and top the entire current vanishes because \(V=0\). The divergence theorem on the convex Lipschitz cap leaves \(\int_{B_{\tau_0}} |V(b,\tau_0)|^2\,db=0\). This is impossible: the section has interior, \(V(\cdot,\tau_0)\) is real analytic, and it tends to one at transverse infinity by the Riemann–Lebesgue lemma in (1). This proves the asserted little-oh bound.

The physical current gives another proof using just one transverse section. At each regular height \(z\) above the host, let \(S_j(z)=\{b:(b,z)\in K_j\}\). Integrating \(\operatorname{div}\operatorname{Im}(\overline U_j\nabla U_j)=0\) over the portion of \(K_j\) above \(z\) gives
\[
 \|U_j\|_{L^2(S_j(z))}\le k_j^{-1}
    \|(\partial_z-ik_j)U_j\|_{L^2(S_j(z))}.                 \tag{3}
\]
Indeed the physical current vanishes on the native rival rim, and completing the remaining bottom flux with \(\partial_z-ik_j\) gives (3) by Cauchy–Schwarz. All integrals use the smooth continuation of the **host** total in the distant rival cap. On a bounded transverse set at \(z\asymp k_j\), the outgoing layer gives \(k_j^{-1}|(\partial_z-ik_j)U_j|=O(k_j^{-2})\): the differentiated radial phase contributes \(|(z-y_n)/|x-y|-1|=O(z^{-2})\) and the differentiated amplitude costs \(O((k_jz)^{-1})\). The incident plane cancels in this derivative. Since the actual positively scaled sections are bounded and contain a fixed disk around some bounded center at a height strictly between zero and the top, (3) and (1) would force \(V\) to vanish on that transverse disk. This again contradicts analyticity and the value at transverse infinity. Choosing a regular slice in a small interval of heights preserves a common fixed interior disk.

**What worked.** The Fresnel-scaled exact wall is a bounded space-time cap. Conservation of transverse wave mass forbids this geometry even when the Fresnel field has individual zeros or the silhouette lacks axial symmetry.

**Where it stops.** A diverging length \(1\ll L_j\ll k_j\) in host units collapses onto \(\tau=0\), where (1) has discontinuous initial data. The cap argument gives no bound independent of frequency and no identification of two arbitrary fixed-frequency shapes.
