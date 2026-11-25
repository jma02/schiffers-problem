# Negative curvature required of a low-frequency planar sound-hard rival

## Experiment 1. A lower bound for the first mixed eigenvalue

Let \(K\) be a bounded planar Jordan domain with \(C^2\) boundary and \(\overline K\subset B_L\), where \(L\) is the radius. Orient its boundary counterclockwise and count convex curvature as positive. Write
\[
C_-(K)=\int_{\partial K}\max\{-\kappa,0\}\,ds .
\]
On \(G=B_L\setminus\overline K\), prescribe zero Dirichlet data on the circle and homogeneous Neumann data on the obstacle. If \(C_-(K)<\pi\), its first mixed eigenvalue satisfies
\[
\lambda_1(G)\ \ge\ \frac{\cos^2(C_-(K)/2)}{4\pi^2L^2}. \tag{1}
\]

**Relative perimeter inequality.** Let \(A\) be a connected positive superlevel component of a smooth test function supported away from the outer circle. Choose a level regular for both the function and its restriction to the inner wall. Write \(a=|A|\) and let \(p\) be the length of its free boundary. We claim
\[
p\ge \sqrt{a/\pi}\,\cos(C_-(K)/2).
\tag{2}
\]
When \(p\ge\sqrt{a/\pi}\) this follows immediately. Otherwise regard the closure of the exterior of \(K\), including infinity, as a disk on the sphere. The free faces of \(A\) are finitely many disjoint simple closed curves or simple crosscuts of this disk. Indeed the regular level set is a compact one-manifold transverse to its boundary. The component \(A\) lies on the bounded side of at least one of its faces. One way to see this is to cut the disk successively on all faces. Each cut separates its current cell into two, by planar Jordan separation, so the cells form a tree under common-face adjacency. There is an edge on the path from the cell of \(A\) to the cell containing infinity. The first such edge separates them even if all the other cuts are removed. The open set above the level fills its own cell since all its free boundary was cut.

If this face is closed, \(A\) lies inside the bounded planar Jordan curve formed by that face. Plane isoperimetry gives \(a\le p^2/(4\pi)\), a contradiction. Thus the face is a crosscut \(\gamma\), and the bounded component \(H\) of \((\mathbb R^2\setminus\overline K)\setminus\gamma\) contains \(A\). Its boundary consists of the crosscut and a boundary arc of \(K\). This also follows directly by adjoining the crosscut to the two arcs between its endpoints on the Jordan wall.

Fix an endpoint \(x_0\) of \(\gamma\). Choose \(z\in\overline H\) maximizing \(|z-x_0|=r\). Then \(r\ge\sqrt{a/\pi}>p\). The points of \(\gamma\) have distance at most \(p\) from \(x_0\). For every unit direction \(e\) satisfying \((z-x_0)\cdot e>p\), every maximum of \(x\mapsto x\cdot e\) on \(\overline H\) therefore occurs at a point \(q\in\partial K\setminus\gamma\). Locally \(H\) lies on the exterior side of \(K\). At such a support point \(e=-\nu_K(q)\), and the second derivative of the supporting functional along the wall is \(\kappa(q)\le0\). Here the acceleration along the arclength-parametrized wall is \(-\kappa\nu_K\). These directions \(e\) form an arc of length \(2\arccos(p/r)\). By the one-dimensional area formula the image of \(\{\kappa\le0\}\) under \(-\nu_K\) has length at most \(C_-(K)\). It follows that
\[
2\arccos(p/r)\le C_-(K),
\]
which proves (2).

Since \(a\le\pi L^2\), (2) implies \(p\ge a\cos(C_-/2)/(\pi L)\). Sum over all components and integrate the inequality for superlevels of \(w^2\), where \(w\) is a real smooth test compactly supported away from the outer circle. Sard's theorem allows the exceptional levels of both traces to be discarded. Coarea and Cauchy–Schwarz give
\[
\frac{\cos(C_-/2)}{\pi L}\int_G w^2
\le \int_G 2|w||\nabla w|
\le 2\|w\|_2\|\nabla w\|_2.
\]
Such tests are dense in the mixed form domain, by the smooth-boundary extension and zero-trace approximation at the disjoint outer boundary. This proves (1).

**Application to one incident wave.** Fix a planar \(C^2\) true sound-hard obstacle \(D\) with connected exterior. Choose a ball \(B_L\) containing \(\overline D\). For all sufficiently small \(k>0\), the fixed-shape low-frequency layer estimate and phase-current inclusion in [the low-frequency analysis](low-k-limit.md) put every equal-far-field rival \(K\) inside \(D\) and give \(\Re u_D>0\) on \(\partial B_L\), uniformly over incidence. For a connected \(C^2\) rival with connected exterior, the inner wall is a Jordan curve. Rellich uniqueness gives \(u_K=u_D\) on the true exterior. If \(k^2<\lambda_1(G)\), testing the real Helmholtz equation with its negative part shows \(\Re u_K\ge0\) on \(G\). The strong minimum principle and positive outer trace give strict positivity. Applying the integral Helmholtz equation on each of the two exteriors truncated at \(\partial B_L\), with zero inward Neumann flux and identical fields on the outer circle, gives
\[
\int_{D\setminus\overline K}\Re u_K=0.
\]
Thus \(D=K\), since strict containment of regular domains leaves a shell of positive area. In particular, for any fixed \(\delta>0\), one prescribed wave identifies \(D\) against all connected rivals with \(C_-(K)\le\pi-\delta\) for sufficiently small \(k\). More explicitly, every unequal connected rival must obey
\[
C_-(K)\ \ge\ 2\arccos(2\pi k L)
\qquad (2\pi kL<1) . \tag{3}
\]
The small-frequency inclusion and outer positivity must also hold in (3). Thin smooth convex obstacles have \(C_-=0\) even when their aspect ratios and quasidisk constants diverge.

**What worked.** Supporting lines of a bounded chamber convert the directions hidden behind a short cut into a lower bound on concave turning of its wall. This gives a deterministic one-wave uniqueness class and a quantitative necessary condition on any rival. **Where the proof stops.** A connected admissible wall can have arbitrarily large concave turning. The support argument on its own cannot rule out unrestricted rivals.

## Experiment 2. Several small mixed modes at concave turning arbitrarily close to π

In a fixed rounded rectangle, cut a smooth bay which enters through its left edge and extends along the positive horizontal axis to a cap near \(x=3\). Through its central length its two sides are
\[
y=\pm w_t(x),\qquad w_t(x)=t^3+(t-t^3)g(x), \quad t\downarrow0 .
\]
Choose a smooth fixed \(g\colon[0,3]\to[0,1]\) with two interior disjoint plateaux of positive length at height one. Place three positive-length zero plateaux, one before, one between and one after the wide plateaux. Make \(g\) constant zero near the ends as well. The remaining solid \(K_t\) is a single Jordan obstacle. Round the two entrance corners by outward-convex arcs of the solid, restricted to a distance \(O(t^3)\) from the corners. Connect the parallel sides near \(x=3\) with a smooth cap whose tangent turns clockwise by \(\pi\). Such a cap can be constructed by integrating a smooth monotone tangent angle from \(0\) to \(-\pi\), constant near both ends and symmetric about \(-\pi/2\), then scaling to cross a width \(2t^3\). The symmetry makes its endpoints have equal longitudinal coordinate. The outside boundary and entrance turn only in the convex direction. Along the two graphs the total absolute turning is at most \(2\int_0^3|w_t''(x)|\,dx=O(t)\). Consequently
\[
\pi\le C_-(K_t)\le\pi+O(t).
\]

On a fixed ball minus \(K_t\), take two disjoint trial functions, each equal to one throughout its respective wide plateau and tapering to zero on neighboring thin plateaux. Split the middle thin plateau into disjoint fixed-length tapering intervals. Take the trial functions constant transversely in the bay and zero elsewhere. The squared norms are at least \(c t\); energies are at most \(C t^3\), since their longitudinal derivatives are bounded and supported in the thin parts. Min-max gives \(\lambda_2\le C' t^2\). The same construction works for any fixed number of wide plateaux. The enclosing ball, the exterior connectivity and the number of obstacle components remain fixed throughout. The construction concerns the mixed spectrum only and does not give identical scattering.

**What worked.** The threshold \(\pi\) for a shape-uniform positive mixed spectral gap is sharp as a supremum over curvature budgets. Even two or more vanishing eigenvalues do not force an asymptotic concave turning greater than \(\pi\). **Where the construction stops.** It supplies low-energy test spaces, but it does not force a repeated eigenvalue at a prescribed frequency or the exact outer Cauchy traces of the physical scattered field. Those conditions may still exclude this degeneration from an inverse-scattering counterexample.

Connectedness of the rival is essential to the curvature-only spectral assertion. Split the bay model into two separate solids, one above and one below, and leave the channel open at both ends. Use graphs \(y=\pm w_t(x)\) on their facing sides, with horizontal straight continuations near each end. Close each obstacle by convex-rounded corners and exterior sides, without joining the two obstacles at either end. All the concave turning now occurs on the graphs, so the sum of the two curvature budgets is \(O(t)\). The same disjoint test functions supported in the wide portions between narrow plateaux give \(\lambda_2=O(t^2)\). This geometric test does not require a sound-scattering hypothesis.

## Experiment 3. Index of the two physical gradient extrema

In a smooth annular shell with normal derivative zero on both walls, double a real tangent gradient field across the walls. Its normal component is reflected oddly and its tangential component evenly, giving a continuous vector field on the doubled torus. For isolated zeros the Poincaré–Hopf index relation is
\[
2\sum_{\text{interior}}\mathrm{ind}+\sum_{\text{boundary}}\mathrm{ind}_{\rm doubled}=0.
\]
The low-frequency imaginary part at the outer true analytic wall has two nondegenerate saddles and no other boundary critical points. Their two doubled indices are each \(-1\). An inner boundary maximum and minimum, with both nondegenerate extrema in the doubled surface, already supply the remaining \(+2\). Both large sign masses found in [the collar experiment](low-k-limit.md) can therefore coexist with the index equality.

A smooth model realizes this configuration explicitly for any round shell \(a<r<b\). Take \(v=A(r)\cos\theta\) with \(A>0\), \(A'(a)=A'(b)=0\), and \(A'<0\) on \((a,b)\). Choose \(A''(a)<0<A''(b)\), as for \(A=2+\cos(\pi(r-a)/(b-a))\). There are precisely four boundary critical points, with two outer saddles and two inner extrema, and no interior critical point. To match the static outer collar exactly, one may instead use \(A=2b\cosh(\log(r/b))\) on a fixed collar of \(b\). Its logarithmic radial derivative has the prescribed sign there. Extend \(-A'\) to a smooth positive function in the interior that vanishes linearly at \(a\). Adding an arbitrarily large positive bump to this function away from the collar makes the inner amplitudes arbitrarily large, after integrating inwards from the fixed collar value. This preserves all four indices and both Neumann walls.

**What worked.** The doubled index formula accounts exactly for all critical points required by a shell with two boundary circles, even with large excursions of both signs. **Where the model stops.** The model field need not satisfy the Helmholtz equation. It rules out a contradiction from the four local indices, collar gradient and excursion amplitudes alone.
