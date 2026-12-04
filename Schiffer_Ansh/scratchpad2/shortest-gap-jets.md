# Four real contact equations and the cubic profile of a buried soft wall

Fix a planar analytic Jordan host \(W\), the sound-soft condition, and the physical total \(U(s,t;k,\alpha)\) for the incident plane with wavenumber \(k>0\) and direction \((\cos\alpha,\sin\alpha)\). Here \(s\) is arclength on a local wall arc, \(t\) is signed Euclidean distance along its outward normal, and \(t<0\) is inside. Only the native continuation from this true wall is used. Around a fixed limiting illumination it exists on a common small two-sided chart and depends smoothly on the two illumination parameters there. This follows from local forward continuity and analytic Dirichlet estimates on the fixed wall, applied also to parameter differences or, for a frequency derivative, to the harmonic lifts \(e^{kz}U\). [John's two-exit and continuation argument](https://github.com/jma02/schiffers-problem/blob/9d89b8e/scratchpad/unconditional-round/128-wall-clearance.md)

Set \(q=U_t(s,0;k,\alpha)\), \(L=(q,q_s)\in\mathbb C^2\simeq\mathbb R^4\), and \(J=(q_{ss},q_{sss})\). Suppose \(L=0\) at \(\xi_0=(s_0,k_0,\alpha_0)\) and
\[
       \det_{\mathbb R}\big[\,L_s,\ L_k,\ L_\alpha,\ J\,\big]\,(\xi_0)\ne0.
\]
Then no sequence of strictly buried equal-data smooth rivals can have a closest wall pair with outer foot and illumination tending to \(\xi_0\) and distance tending to zero. This includes jointly varying frequency and direction *on* the exceptional set where the exterior already has common zero arcs. The test uses the jets of a specified reference family; each proposed collision still compares a single traveling-wave column. If every possible limiting closest foot for a given illumination either fails John's two-exit condition or passes this determinant test, one whole neighborhood of that illumination has a common strictly positive burial clearance.

## Experiment 1. Normalize the pair of Cauchy defects

Write the physical normal chart as \(\gamma(s)+t n(s)\) and define the signed curvature by \(\gamma''=\kappa n\). The Laplacian of a scalar there is
\[
 \partial_{tt}-\frac{\kappa}{1-\kappa t}\partial_t
 +\frac{1}{(1-\kappa t)^2}\partial_{ss}
 +\frac{\kappa' t}{(1-\kappa t)^3}\partial_s .
\]
Since \(U(s,0)=0\), Helmholtz gives \(U_{tt}=\kappa q\) and \(U_{ttt}=-q_{ss}+(2\kappa^2-k^2)q\) on the wall. On compact parameter neighborhoods, uniformly also after a tangential derivative, one has
\[
 G(s,h;k,\alpha)=
 \frac{U(s,-h;k,\alpha)}
 {-h[1-\kappa h/2+(2\kappa^2-k^2)h^2/6]}
     =q-h^2q_{ss}/6+O(h^3).
\]
For \(\sigma=h^2\ge0\), the pair \((G,G_s)\) is \(C^1\) in \((\xi,\sigma)\) up to zero: its analytic Taylor remainder is \(h^3\) times a smooth function of \(h,\xi\). At \((\xi_0,0)\) its derivative has columns \(L_s,L_k,L_\alpha,-J/6\). Under the determinant hypothesis this implies a lower bound \(c(|\xi-\xi_0|+\sigma)\) for the norm of the pair on a neighborhood, by Taylor expansion. In the unnormalized variables this gives
\[
 |U(s,-h)|+|U_s(s,-h)|\ \ge\
 c' h\bigl(|\xi-\xi_0|+h^2\bigr)
\]
there, since the transformation to \((G,G_s)\) has norm at most \(C/h\).

At a closest point of a strictly buried smooth rival the true normal segment is free up to its endpoint, so the continued field agrees with the physical field of the rival in its local exterior by uniqueness. The rival wall is tangent to the parallel curve \(t=-h\). Both \(U(s,-h)\) and \(U_s(s,-h)\) vanish. This contradicts the bound; without the determinant assumption it still gives the universal necessary jet matching
\[
 (q,q_s)(s,k,\alpha)=\tfrac16 h^2(q_{ss},q_{sss})(s,k,\alpha)+O(h^3).
\]
For the clearance conclusion take a hypothetical sequence of global minimizers and pass to a convergent subsequence on the compact host wall. The calculation also applies to locally parallel tangencies accessible from the wall along a free normal segment.

At a **single prescribed illumination** the Taylor identity gives a quantitative test without frequency or direction derivatives. Suppose the normalized pair \((G,G_s)\) has a certified holomorphic normal-parameter bound \(M\) on \(|h|\le b\) uniformly on a tested wall arc, including nonvanishing of the scalar denominator after removing the factor \(h\). For \(H<b\), a sufficient condition excluding every closest foot on that arc at every gap \(0<h\le H\) is
\[
 \inf_{s}\operatorname{dist}_{\mathbb R^4}
       \bigl(L(s),\,\{uJ(s):0\le u\le H^2/6\}\bigr)
       >\frac{M(H/b)^3}{1-H/b}.
\]
Indeed Cauchy's coefficient estimate gives the right side as a bound for the cubic-and-higher Taylor remainder of the pair, using the same Euclidean norm on the complexified normal slice and its real restriction. Here the two complex physical phases mean that, when continuing \(h\) complexly, one extends the four real component functions separately to define that norm. A finite list of overlapping arcs with their local bounds covers the whole wall. This tests one measured column of a known analytic reference and includes the sign of the real scalar multiplying \(J\).

**What worked.** The tangent condition supplies a second complex equation. Dividing by the curvature-dependent scalar removes the order-\(h\) defect even at nearby nonzero conormals. **What failed.** Two exits at the limiting wave do not imply this determinant is nonzero. In particular the determinant needs a third-order lowest phase, since \(L_s=(0,q_{ss})\) at a contact. The previous [fixed-host band clearance](chamber-frequency-clearance.md) already covers each fixed direction everywhere and covers varying pairs outside the exterior-arc exception set. The added exclusion here concerns joint variation that can remain inside that set.

## Experiment 2. Blow up a third-order contact

Suppose a closest-pair sequence does exist, with \(h_j\downarrow0,\ \xi_j=(s_j,k_j,\alpha_j)\to\xi_0\). Assume one fixed real quadrature \(u=\Re(cU)\) has order three at the limit, the smallest order allowed by John's two exits. For its scalar conormal \(p=\Re(cq)\), this says \(p_{ss}(\xi_0)\ne0\) and \(p=p_s=0\). Put \(b=p_{ss}(\xi_0)/6\). In the moving normal chart the scaled fields obey
\[
 h_j^{-3}u(s_j+h_jX,h_jY;k_j,\alpha_j)
          \ \longrightarrow\ b\,\Im(Z^3+Z),\qquad Z=X+iY .
\]
Indeed \(p(\xi_j)/h_j^2\to b,\ p_s(\xi_j)=O(h_j^2)\) by Experiment 1. The Taylor monomials of order at most three are then \(bY+3bX^2Y-bY^3\) after rescaling, using the two normal derivative identities. The convergence holds with every fixed number of derivatives on bounded scaled boxes by the uniform analytic bounds. The lower branch through the contact \(Z=-i\) is
\[
                   Y=-\sqrt{1+3X^2}.
\]
It has nonzero vertical derivative of the defining field at every finite \(X\). For each fixed \(M\), the rival boundary through the closest point therefore follows the single nearby zero graph for \(-M\le X\le M\), converging there in \(C^2\). To see that the graph is actually occupied, the analytically continued native field and the rival agree in a fluid-side neighborhood of the starting point reached along the normal. Continue that equality along the occupied arc in a narrow tube of the limiting regular zero graph. At a limiting point of the occupied arc the smooth rival wall and its connected local fluid side give continuation from the preceding fluid patch; the implicit graph is unique there. The arc is open and closed on every shorter compact graph segment. This rules out a jump to a different nodal branch or a premature endpoint inside the tube.

In physical coordinates \(h_j|\kappa_{K_j}|\to3\) at the nearest point, since the scaled normal charts converge smoothly to a rigid Euclidean chart. For every exponent \(p>1\), these local arcs alone cost at least \(c_p h_j^{1-p}\) in \(\int_{\partial K_j}|\kappa_{K_j}|^p d\ell\). At exponent one their limiting lower cost in any fixed neighborhood of \(s_0\) is \(2\pi/3\), by first taking the limit on \([-M,M]\), then \(M\to\infty\) in the turning angle of the graph. Thus a uniform \(L^p\) curvature budget for any \(p>1\) excludes this minimal contact even when the four-jet determinant vanishes.

For a sequence of **convex** rivals, at most three distinct well-separated simultaneous third-order closest points can occur, by the \(2\pi\) total turn of a convex curve. If three limiting points \(p_1,p_2,p_3\) are noncollinear, the convex Hausdorff limit is necessarily their equilateral triangle. Indeed for each \(p_i\) the scaled hyperbola provides, by taking \(M\) arbitrarily large, a whole open interval of outward normal angles of width \(2\pi/3\) centered on the host normal. For every direction in that interval, support points of the convex rivals tend to \(p_i\), by the continuous sweep of normals on the converging graph. The three normal intervals have pairwise disjoint interiors: an overlap would give \((p_i-p_j)\cdot v=0\) on an open set of unit directions. They therefore cover the circle except for endpoints. By continuity the support function of the limit is that of \(\operatorname{conv}\{p_1,p_2,p_3\}\) in every direction. Its three exterior angles are \(2\pi/3\), proving the assertion. No vertices away from these three points are possible.

If the maximal limiting vanishing order of the two-phase pencil is six, its *whole* normalized blowup plane is \(\operatorname{span}_{\mathbb R}\{\Im R,\Im R^2\}\), where \(R=Z^3+Z\). In fact use the real Taylor coefficients in scaled coordinates up to order six as the norm on this pencil. At the limiting unscaled parameters its order-six jet is injective, so the norm for a physical unit coefficient is bounded below by \(c h_j^6\). The normalized tails of degree at least seven tend to zero on each bounded box. Take an orthonormal basis in this jet norm, starting with the normalized third-order real phase. Each subsequential limit is an independent pair of harmonic polynomials of degree at most six, zero on \(Y=0\); the rescaled equation tends to the Euclidean Laplacian. Each polynomial is therefore \(\Im P(Z)\) for \(P\) real-coefficient. Both vanish on the lower hyperbola just proved. For independent complex variables \(Z,V\), its complexification is the irreducible conic \(Z^2+ZV+V^2+1=0\) (its projective quadratic form is nonsingular). Thus \(P(Z)-P(V)\) is divisible by this conic and by \(Z-V\), hence by \(R(Z)-R(V)\). On a generic fiber of the monic cubic \(R\), \(P\) takes one value. Writing \(P=C(R)+ZD(R)+Z^2E(R)\) by polynomial division shows \(D=E=0\). The degree cutoff now gives \(P=C_0+C_1R+C_2R^2\); the two independent limits give the claimed plane.

**What worked.** A closest point decides the sign and scale of the lower-order perturbation of the cubic harmonic polynomial, without any prior curvature estimate on the rival. **Where it stops.** This is a boundary contact in a physical analytic continuation collar. A slit tip in John's [simple-third chamber limit](https://github.com/jma02/schiffers-problem/blob/9d89b8e/scratchpad/unconditional-round/131-native-pair.md) can instead carry a square-root singularity on its free-gap side. The hyperbolic profile above describes an approaching smooth material wall at the host wall; it does not assign a tip exponent to that interior limiting screen.

## Experiment 3. Every contact order costs curvature on the scale of the gap

Fix a compact positive frequency band \(I\), retain **all** incident directions, and allow any number of smooth components of the rival. There exist \(h_0,\tau>0\), depending on \(W,I\), such that any strict match with closest wall distance \(h<h_0\) has a rival boundary arc of length at most \(h/4\), contained in the closed ball of radius \(h/4\) about a nearest rival point, with
\[
                 \int_{\rm arc}|\kappa_K|\,d\ell\ge\tau .
\]
If the contacted boundary component is shorter than \(h/4\), take the entire component. In particular every family of possible rivals satisfying \(\int_{\partial K}|\kappa_K|^p\,d\ell\le C\) for a fixed \(p>1\) has a common positive burial clearance jointly in all \(k\in I,d\), including parameters in the exterior exception set. Hölder gives \(\tau\le C^{1/p}(h/4)^{1-1/p}\) whenever \(h<h_0\). Uniform integrability of the curvature integrals on short arclength arcs suffices as well. For a fixed \(C^2\) planar host which admits a strict match at any wave, its wall is analytic by the local nodal-branch theorem cited at the start, so this conclusion applies there also.

To prove the cost, take any supposed sequence \(h_j\downarrow0\) and choose rigid orthonormal coordinates at a nearest host foot. Scale lengths by \(h_j\), so the two nearest points are \(0,-i\), and the common tangent is horizontal. The fixed real native phase \(\Re U\) at a limiting foot and illumination is nontrivial by the incident standing wave at infinity. Its finite vanishing order is bounded by one common integer \(M\) over the compact wall and wave set: the native chart derivatives converge at converging parameters and one finite Taylor jet is nonzero at each limit. Normalize the scaled real Taylor jet through degree \(M\) of this phase to coefficient norm one. Before normalization its norm is at least \(c h_j^M\) along this subsequence by the nonzero limiting unscaled jet. The uniform analytic remainder tends to zero on every fixed scaled box. A subsequence thus converges to a nonzero real harmonic polynomial of degree at most \(M\), because the scaled Helmholtz potential tends to zero. The true wall tends to the real axis and has zero trace, so this polynomial is \(\Im P(Z)\) with \(P(Z)=\sum_{m=1}^M c_m Z^m\) real-coefficient. Normalize its largest coefficient in modulus to one by a further constant scaling.

On a contacted component with sufficient length, orient its arclength at \(-i\) to point along the positive real axis. On the arc of scaled length \(1/4\) let \(T_j\) be its total unsigned turning. At every scaled arclength \(x\in[0,1/4]\) its position has distance at most \(xT_j\) from \(x-i\), by integrating the tangent. The actual native continued field vanishes along this whole arc: it agrees on the fluid side at the first contact, and continuation propagates that equality along the short smooth boundary in the same chart. If \(T_j\to0\), the limiting polynomial vanishes on this second horizontal segment as well. For finite degree this is impossible; a nonconstant real \(P\) of degree \(m\) gives \(\Im P(x-i)\) of degree exactly \(m-1\), with leading coefficient \(-mc_m\). An arbitrarily short whole closed component instead has total unsigned turning at least \(2\pi\).

There is an explicit angular lower limit in terms of \(M\). Set \(x_i=i/(4M)\), \(1\le i\le M\), and \(A_{im}=\Im (x_i-\mathrm i)^m\), where \(\mathrm i^2=-1\) and \(i\) in \(x_i\) indexes rows. The real matrix is invertible since the column polynomials have all degrees zero through \(M-1\) with nonzero leading coefficients. Some \(|\Im P(x_i-\mathrm i)|\ge1/\|A^{-1}\|_{\infty}\). On \(|Z|\le2\) its spatial gradient has norm at most \(L_M=\sum_{m=1}^M m2^{m-1}\). Comparing the scaled boundary value zero to this sample and passing to the limit gives
\[
 \liminf_j T_j\ \ge\
 \min\left\{2\pi,\frac{4}{L_M\|A^{-1}\|_{\infty}}\right\}.
\]
The matrix norm is induced by the vector maximum norm. Half of the displayed positive constant works for all sufficiently small gaps by compactness. No numerical value of the host-dependent \(h_0\) is inferred.

**What worked.** At every finite order a nonzero normalized harmonic polynomial cannot vanish on two parallel segments. A small-turn rival would create exactly those segments, even if it has other branches, components or internal channels. **What failed.** A total-curvature bound on the entire wall at exponent one permits concentration of turning on short arcs. Such a global bound alone is compatible with this necessary local cost.

## Experiment 4. A square contact test in every spatial dimension

Let \(W\subset\mathbb R^n\), \(n\ge2\), be a fixed bounded host with smooth connected exterior and real-analytic wall near the proposed closest foot. Use local coordinates \(s=(s_1,\ldots,s_{n-1})\) and the outward signed distance \(t\). Put
\[
 L=(q,\partial_{s_1}q,\ldots,\partial_{s_{n-1}}q),\qquad
 J=(\Delta_\Gamma q,\partial_{s_1}\Delta_\Gamma q,\ldots,
                     \partial_{s_{n-1}}\Delta_\Gamma q).
\]
The parameter \(\xi=(s,k,d)\) has \(2n-1\) real coordinates in a direction chart, whereas \(L\in\mathbb C^n\) has \(2n\) real coordinates. At \(L(\xi_0)=0\), full rank of the square matrix \([D_\xi L,\ J]\) excludes every approaching closest pair near \(\xi_0\), with the same quantitative \(h(|\xi-\xi_0|+h^2)\) lower bound for the norm of the native total and its \(n-1\) tangential derivatives at depth \(h\).

Indeed in these coordinates \(\Delta U=U_{tt}+H(s,t)U_t+\Delta_{\Gamma_t}U\), with \(H=\partial_t\log\sqrt{\det g(s,t)}\) and \(g\) the parallel-surface metric. At the true wall \(U_{tt}=-Hq\), and differentiation yields \(U_{ttt}=-\Delta_\Gamma q+(H^2-H_t-k^2)q\). The derivative of the tangential operator's coefficients multiplies tangential jets of the identically zero wall trace, hence contributes zero. Normalize \(U(s,-h)/(-h)\) by the scalar \(1+Hh/2+(H^2-H_t-k^2)h^2/6\), evaluated with the curvatures at \(t=0\). Its value and tangential derivatives have the form \(L-h^2J/6+O(h^3)\). All tangential derivatives at a nearest rival point vanish because the two tangent hyperplanes are parallel and the true parallel-surface chart spans that plane. The half-space derivative argument of Experiment 1 applies without change.

There is also a dimension-independent curvature conclusion on any compact family of such analytic native charts. At a closest point \(x_K\) of a smooth matching rival there are \(c,h_0>0\) such that
\[
   h\sup_{\partial K\cap\overline B(x_K,h/4)}
          |\mathrm{II}_{K}| \ \ge\ c
   \qquad(0<h<h_0).
\]
Otherwise take the same finite-order normalized real phase and rigidly scale by \(h\) at the true foot. Its nonzero harmonic-polynomial limit vanishes on the hyperplane \(Y_n=0\). In every unit direction \(v\) tangent to the rival at the scaled nearest point \(-e_n\), follow a unit-speed intrinsic geodesic there to scaled length \(1/4\). Compact smooth boundary guarantees existence over the segment; for \(C^2\) an arc-length geodesic exists for the continuous geodesic equation and extends by compactness, with uniqueness unnecessary. Its Euclidean acceleration is normal and bounded by the scaled second fundamental form. The resulting paths converge uniformly to \(-e_n+\ell v\), \(0\le\ell\le1/4\), even without a common injectivity radius. Native agreement propagates along each short wall path as before. The limiting harmonic polynomial vanishes on an open disk in the parallel plane \(Y_n=-1\), hence on that full plane by polynomial identity. Odd reflection across each of the two planes makes it periodic in \(Y_n\), forcing independence of \(Y_n\) and consequently zero. This contradiction proves the bound. It gives all-direction clearance in arbitrary dimension for a uniformly bounded second fundamental form on the rivals, when the fixed true wall is analytic. A single controlled host patch gives the corresponding local result there.
