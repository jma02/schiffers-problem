# Tangential phase current of a planar sound-hard obstacle

Let \(U=e^{ikd\cdot x}+w\) be the total Neumann field in the exterior of a bounded \(C^2\) Jordan obstacle. Orient its wall counterclockwise and set \(j=\Im(\overline U\,\partial_\tau U)\). An infinite fixed-data convex family would require every sufficiently late candidate to have \(j\) strictly of one sign on its entire wall, by the shell stream-function argument in [the convex-core experiment](hard-finite-visible.md). This note tests whether a single physical wave can have that property.

## Experiment 1. A uniform low-frequency exclusion and one-wave uniqueness

**Theorem.** There is an absolute \(a_*>0\) with the following property. Suppose a planar \(C^2\) obstacle \(D\) is star-shaped about \(c\in D\), is contained in \(B(c,a)\), and \(ka<a_*\). Then its physical tangential current takes both signs, for every incident direction. Every admissible equal-data \(C^2\) rival \(K\) satisfies \(K\subseteq D\). If the rival is star-shaped about any of its points, then \(K=D\). No bound on the rival's original size or curvature enters. The inclusion argument adapts the [three-dimensional volume comparison](hard-positive-field.md); the new issue in two dimensions is the logarithmic outgoing constant mode.

Scale to \(k=1\), translate \(c=0\), and remove the constant incident phase. Hereafter \(a\) denotes the scaled radius. Fix a sufficiently small absolute \(R<1/4\). For the outgoing Dirichlet-to-Neumann operator \(T\) on the circle of radius \(R\), all its Fourier multipliers \(T_n=(H^{(1)}_{|n|})'(R)/H^{(1)}_{|n|}(R)\) satisfy \(-\Re T_n\ge 2R\). Indeed \(-\Re T_0\sim1/(R|\log R|)\) at zero. For \(n\ge1\) the recurrence gives \(-\Re T_n\ge n/R-|H^{(1)}_{n-1}|/|H^{(1)}_n|\ge n/R-1\). The modulus ratio bound follows from the positive integral with factor \(\cosh(2nt)\). [Nicholson's integral, equation 10.9.30](https://dlmf.nist.gov/10.9.E30)

For \(\phi\in H^1(\Omega)\) on \(\Omega=B_R\setminus\overline D\), write \(M=\int_\Omega|\phi|^2,\ P=\int_\Omega|\nabla\phi|^2,\ S=\int_{\partial B_R}|\phi|^2\). The divergence theorem applied to \(x|\phi|^2\), the sign \(x\cdot\nu_D\ge0\), and Young's inequality give
\[
  2M\le RS+2R\sqrt{MP},\qquad M\le RS+R^2P.
\]
Consequently the truncated form satisfies
\[
  \Re \big\{\int_\Omega(|\nabla\phi|^2-|\phi|^2)-\langle T\phi,\phi\rangle\big\}
  \ge (1-R^2)P+RS.
\]
This bound is independent of the obstacle. So is the near-origin estimate
\[
 \|\phi\|_{L^2(B_{2a}\setminus\bar D)}
 \le C_R a\sqrt{1+\log(R/a)}\,(\sqrt P+\sqrt S),\qquad 2a<R.
\]
Indeed for almost every angle the part exterior to \(D\) is an interval \((\rho(\theta),R)\). For \(r\) in that interval, Cauchy–Schwarz gives
\[
 |\phi(r,\theta)|^2\le 2|\phi(R,\theta)|^2+
 2\log(R/r)\int_r^R|\partial_s\phi(s,\theta)|^2s\,ds .
\]
Integrate \(r\,dr\,d\theta\) up to \(2a\), using \(\int_0^{2a}r\log(R/r)\,dr=O(a^2[1+\log(R/a)])\). Density gives the estimate for all \(H^1\) functions.

Take a fixed smooth \(\eta\) which is zero on \([0,1]\) and one on \([2,\infty)\). Set \(I=e^{id\cdot x}\), \(b=1+\eta(|x|/a)(I-1)\), and \(v=U-b\). Then \(v\) has zero wall Neumann data and is outgoing beyond \(2a\). Its forcing \(f=(\Delta+1)b\) is supported in \(B_{2a}\). The terms are \(1-\eta,\ 2\nabla\eta\cdot\nabla I,\ (\Delta\eta)(I-1)\), with \(\eta\) here evaluated at \(|x|/a\). Since \(|I-1|\le 2a\) on the support, \(\|f\|_{L^2(\Omega)}\le C\) uniformly in the obstacle, angle and small \(a\). Test the truncated equation with \(v\), use Cauchy–Schwarz on the support and the two bounds above. This gives
\[
 \|v\|_{H^1(\Omega)}\le C_R a\sqrt{1+\log(R/a)} .
\]

For \(a<R/32\), \(w=v\) in \(R/8<|y|<R/4\). A cutoff that vanishes for \(r\le R/8\) and equals one for \(r\ge R/4\) expresses \(w\) outside \(B_{R/2}\) as a free outgoing volume potential of \((\Delta\chi)w+2\nabla\chi\cdot\nabla w\), up to an overall sign. Both the Helmholtz kernel and its first \(x\) derivative are bounded on \(|x-y|\ge R/4\) by constants depending only on \(R\). Thus
\[
 \sup_{|x|\ge R/2}(|w|+|\nabla w|)\le C_R a\sqrt{1+\log(R/a)} .
\]
Choose \(a_*\) so this bound is below \(1/4\). This choice is universal. In particular \(\Re U\ge \cos R-1/4>0\) on \(\partial B_R\).

Choose orthonormal \(v_1,v_2\) with \(|d\cdot v_i|=1/\sqrt2\). If an equal-data rival attains a support value at least \(R/2\) in any of the four signed directions \(v=\pm v_i\), the attaining point has outward normal \(v\). The straight ray from that point in direction \(v\) lies outside both obstacles. Rellich uniqueness therefore identifies the physical fields up to this wall point, where Neumann would require \(|\partial_v w|=1/\sqrt2\). This contradicts the uniform gradient bound. Hence every rival lies in \(B_{R/\sqrt2}\).

If \(L\) is either \(D\) or any star-shaped rival, the real part \(u_L\) of its field is positive on \(\partial B_R\) by the common far field. Choose a star center \(q\in L\). The function \(h=\cos|x-q|\) is positive in \(B_R\), satisfies \((-\Delta-1)h=\sin|x-q|/|x-q|>0\), and its outward normal derivative on the inner boundary of \(B_R\setminus\bar L\) is nonnegative. For \(g=(u_L)_-\), integration by parts gives \(\int(|\nabla g|^2-g^2)=0\). Writing \(g=h(g/h)\) gives the sum of \(\int h^2|\nabla(g/h)|^2\), \(\int [(-\Delta-1)h]g^2/h\), and \(\int_{\partial L}\partial_{\nu_{\rm ext}}h\,g^2/h\). Thus \(u_L\ge0\). The strong minimum principle for \(\Delta u_L=-u_L\le0\) and the Hopf lemma with homogeneous Neumann data show \(u_L>0\) in the exterior inside \(B_R\), including its inner trace.

In particular the true wall phase has a smooth periodic lift in \((-\pi/2,\pi/2)\). A constant lift would give both zero Dirichlet and zero Neumann data for a nonzero real phase of \(U\), hence its vanishing in the entire exterior. This contradicts the incident plane wave and \(w=o(1)\) at infinity. The derivative of the nonconstant lift has both signs, as does \(j\).

Finally integrate the Helmholtz equation for \(u_D\) on \(B_R\setminus\overline D\), and for the common field on \(G\cap B_R\), where \(G\) is the unbounded common exterior. Both volume integrals equal the same outer normal flux with minus sign. The boundary of \(G\) may be irregular at wall contacts. Use a cutoff of the distance to \(\overline D\cup\overline K\) vanishing up to \(\epsilon\) and equaling one above \(2\epsilon\). Almost everywhere in this tube the distance gradient comes from a nearest obstacle. The common gradient there is that obstacle's physical gradient, its normal component is \(o(1)\) uniformly as \(\epsilon\to0\), and the tube area is \(O(\epsilon)\). The error tends to zero even with the cutoff derivative \(O(1/\epsilon)\). Since \(u_D>0\), \(K\) cannot contain an open set exterior to \(\overline D\); regularity of the obstacles yields \(K\subseteq D\). For star-shaped \(K\) use its positivity in the reversed comparison to obtain equality.

**What worked.** A localized radial estimate gains an \(a\sqrt{|\log a|}\) factor despite the outgoing zero mode. The plane wave dominates on a fixed enclosing circle and in four support-normal tests, independently of eccentricity or curvature. This proves both sign change and one-wave uniqueness within the star-shaped class, including every convex rival.

**Where it stops.** The argument proves existence of a universal threshold and does not optimize its value. Large obstacles lose the positive fixed-phase comparison. For a non-star-shaped smaller rival the inner-boundary sign used in the comparison may fail.

## Experiment 2. The illuminated front gives both signs at high frequency

Fix a compact \(C^\infty\) planar convex obstacle with everywhere positive curvature. There is \(k_1(D)<\infty\) such that \(j\) has both signs for every \(k>k_1\) and every incident direction. No reflection symmetry is needed.

On any compact illuminated arc \(d\cdot\nu<0\) set \(A=e^{-ikd\cdot x}U|_{\partial D}\). The classical reflected-wave expansion gives \(A=2+O(k^{-1})\) there, with the same order after differentiating the remainder in arclength. The smooth classical symbol expansion for a single hard convex scatterer and the boundary Neumann-to-Dirichlet construction are given in [Theorem 1 and the appendix of the single-obstacle analysis](https://par.nsf.gov/servlets/purl/10347955) and [Theorem 1(i) of Boubendir and Ecevit](https://arxiv.org/pdf/2208.06257). To identify the principal coefficient, the local outgoing normal covector is \(+\sqrt{1-(d\cdot\tau)^2}=-d\cdot\nu\). The incoming derivative is \(ik(d\cdot\nu)I\); its canceled data divided by the outgoing normal multiplier give scattered trace \(I\) at principal order. Hence the total principal trace is \(2I\). Strict convexity excludes another exterior reflection at the chosen illuminated points.

It follows directly that
\[
 j=k(d\cdot\tau)|A|^2+\Im(\overline A\,\partial_\tau A)
 =4k(d\cdot\tau)+O(1).
\]
Choose the two support points with outer normals at oriented angles \(\pm\pi/4\) from \(-d\). Both are illuminated and their oriented tangents have \(d\cdot\tau=\pm1/\sqrt2\). The leading terms have opposite signs and grow linearly. For direction uniformity use the joint incident-direction, boundary-point Kirchhoff kernel in equations (59)–(61), (76)–(78) of the single-obstacle appendix cited above. On the compact set of pairs with \(d\cdot\nu=-1/\sqrt2\), each point has a neighborhood separated from glancing. Transversal reflection there uses ordinary stationary phase with smoothly parameter-dependent phase and symbols; after factoring \(e^{ikd\cdot x}\) its remainders and their arclength derivatives are bounded uniformly on compact subsets of such a neighborhood. A finite cover bounds the errors for all these directions at once.

**What worked.** The two sign tests use only separated illuminated arcs. Shadow-boundary diffraction and shadow-region smallness do not enter.

**Where it stops.** The threshold is for the fixed shape. This estimate gives no uniform threshold over degenerating convex geometries.

## Experiment 3. Perturbing symmetry and restricting the remaining frequency set

For any fixed \(C^{2,\alpha}\) obstacle symmetric about a line parallel to \(d\), its trace and current vector are reflection invariant. The oriented scalar \(j\) changes sign under reflection. It cannot vanish everywhere: some boundary subarc has \(U\ne0\), otherwise both Cauchy traces would vanish identically, and on that subarc \(j=0\) would give a constant phase, again contradicting continuation to infinity. Thus there are two strictly opposite tested values at every \(k>0\).

On any compact positive frequency interval the same conclusion holds for all obstacles in a sufficiently small \(C^{2,\alpha}\) neighborhood, including nonsymmetric ones, and for incident directions in a neighborhood of \(d\). For each fixed frequency choose its two strictly signed test points. The boundary trace and first tangential derivative, pulled back to a fixed wall, are continuous in frequency, incident direction, and small \(C^{2,\alpha}\) changes of shape. One way to see this is to pull back the exact outgoing boundary value problem on a truncated annulus by a diffeomorphism equal to the identity near its outer wall. The forms and finite-radius DtN map vary continuously; invertibility is stable. Local boundary elliptic estimates and Sobolev embedding give continuity of the boundary derivative. A finite subcover of the frequency interval proves the neighborhood statement.

In particular for any fixed smooth positively curved obstacle with a reflection axis parallel to \(d_0\), there is an open cone of incidence directions about \(d_0\) on which \(j\) takes both signs **for every \(k>0\)**. The low- and high-frequency bounds are uniform in direction on this fixed shape. Only the middle compact band needs the continuity argument. An ellipse with nearby oblique incidence is one case with no reflection symmetry of the incident scattering problem.

For a fixed real-analytic wall with positive curvature and fixed \(d\), the frequencies allowing an everywhere strictly positive or strictly negative \(j\) form a **finite union of bounded open intervals** (possibly empty). Experiments 1–2 confine them to a compact subinterval of \((0,\infty)\). The trace, and hence \(j\), are real analytic jointly in local wall parameter and \(k>0\). For clarity, truncate in a fixed circle: the outgoing DtN map and forcing are holomorphic in \(k\) near each positive real frequency. The inverse is locally holomorphic by outgoing uniqueness and elliptic Fredholm theory. Analytic boundary estimates for the homogeneous Helmholtz equation with homogeneous Neumann data on analytic arcs give Cauchy bounds in the wall variable uniformly on smaller complex \(k\)-disks, and hence joint analyticity. The frequencies where \(j>0\) on the whole wall are the complement of the projection of the compact semianalytic set where \(j\le0\) within this band; use finitely many closed analytic wall charts. The projection is globally subanalytic, so its complement has finitely many connected components. Strict positivity is an open condition; apply the same argument to \(-j\). At an endpoint of a positive interval the nonnegative wall current has a zero with \(\partial_\tau j=0\); the negative case is symmetric. [Bierstone and Milman's real subanalytic finiteness theorems](https://www.numdam.org/item/PMIHES_1988__67__5_0/)

**What worked.** The middle band contains open sets of nonsymmetric perturbations of symmetric data where both signs persist. For any fixed analytic positively curved wall the all-frequency question reduces to finitely many candidate intervals.

**Where it stops.** The finiteness statement does not exclude the existence of a nonempty interval for another nonsymmetric shape. Signed winding, the divergence-free current, and zero normal flux alone do not exclude one-sign circulation; annular traveling modes are local countermodels and do not supply the required incident plane wave.

## Experiment 4. Search for a physical counterexample

The deterministic [two-solver numerical study](hard-convex-current-search.md) tested 104,544 shape, frequency and direction combinations. Of 61,792 passing the spectral-resolution screen, 4,725 had nonzero discrete winding. Every retained case had both current signs. A case with winding \(-1\) gave normalized extrema \((-3.32675,2.77592)\) on a 768-node boundary-integral mesh and \((-3.32677,2.77579)\) in a 196-source method-of-fundamental-solutions computation with independent relative Neumann residual \(3.9\times10^{-6}\).

**What worked.** The sign test separates the winding obstruction from the stronger requirement of monotonic phase, including on substantially asymmetric shapes.

**Where it stops.** The resolution filter is heuristic and the finite survey establishes no universal theorem. The analytical possibility of one-sign current at an intermediate frequency for another nonsymmetric convex shape remains.
