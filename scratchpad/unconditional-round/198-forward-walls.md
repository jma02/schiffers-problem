# A wall cannot reach a fixed fraction of the fourth-power radius

A true planar obstacle lies in a disk of radius \(R\). Write \(A=\max(1,kR)\). There is a function \(g(A)=o(A^4)\) as \(A\to\infty\) such that every obstacle matching the prescribed traveling plane wave lies in the concentric disk of radius \(g(A)/k\). One may use the same disk for the **open bounded nonzero chambers** of every matching field. The statement is uniform over one-sided \(C^{1,\mathrm{Dini}}\) obstacles with connected exterior. It leaves the numerical fourth-power enclosure available at each specified size. Isolated exterior zeros are excluded from the definition of this improved guard.

The earlier bound used only the vanishing of the pressure at a farthest point. Here we use the fact that a wall supplies accumulating zeros, however short the visible patch. The [nonforward argument](195-distant-walls.md) rules out such a patch at distances comparable to \(A^4/k\) except in a narrow sector along the incident plane. The scaled field in that remaining sector obeys a one-dimensional free Schrödinger equation. We prove two facts about this limit: its real zeros are isolated, and a curve of zeros of approximating fields cannot shrink to one of them.

## The forward limit

Scale to \(k=1\), let \(m=64\lceil(64A)^2\rceil\), put the disk center at zero, and use incidence \(d=(1,0)\). Take a putative sequence of nonisolated exterior zeros at radii \(\eta m^2\le r\le Bm^2\) with fixed \(\eta>0\) and \(B\) larger than the absolute enclosing constant. The forward-sector lemma gives bounded \(m\theta\), using signed angles near zero. Pass to a subsequence such that \(t=r/m^2\) and \(Y=tm\theta\) at these points converge to \(t_0>0,Y_0\).

Take the native pressure divided by the incident phase,
\[
 V_m(t,Y)=e^{-im^2t\cos(Y/(tm))}U(m^2t,Y/(tm)).
\]
The angular-envelope compactness proof gives a subsequence converging, for \(t\) real, locally uniformly for \(t>0\) and **complex** \(Y\), to
\[
 V(t,Y)=1+t^{-1/2}\int_{-1}^{1}a(v)e^{i(Y+v)^2/(2t)}\,dv .
\]
To see the complex-variable assertion in the same proof, each mode \(|n|\le m\) costs at most \(e^{|\Im Y|/t}\), uniformly on a compact set. Higher orders acquire a factor \(e^{|\Im Y|/(tm)}\) per step in a tail whose majorants already decrease by a factor below one half. The scaled incident phase difference \(m^2t(1-\cos(Y/(tm)))\) tends uniformly to \(Y^2/(2t)\). The weak \(L^2\) limit of the centered angular coefficients therefore gives the formula, with convergence uniform on compact sets by uniform approximation of its continuous kernels. The resulting \(V\) is jointly holomorphic locally around real \(t>0\), entire in \(Y\), and satisfies \(V_t=i V_{YY}/2\) by differentiating under the integral.

For real \(t,Y\), \(|V-1|\le\|a\|_1/\sqrt t\), so all sufficiently late slices have no real zeros. Also \(V(t,Y)\to1\) as \(|Y|\to\infty\) uniformly for \(t\) in any compact subinterval of \((0,\infty)\). Indeed the factors \(a(v)e^{iv^2/(2t)}\) form a compact family in \(L^1\), whose Fourier transforms tend uniformly to zero at frequencies \(Y/t\). Thus no time slice is identically zero, and all real zeros with \(t\ge\delta>0\) lie in a compact set.

## The local roots at a real zero

Write \(V^*(t,Y)=\overline{V(\bar t,\bar Y)}\). At a real zero \((t_0,Y_0)\), let \(l\ge1\) be the order of the zero in \(Y\). Put \(t=t_0+z^2,\ Y=Y_0+z\xi\). Using the differential equation term by term in its Taylor series, the leading polynomial of \(z^{-l} V(t_0+z^2,Y_0+z\xi)\) at \(z=0\), up to a nonzero constant, is
\[
 P_l(\xi)=l!\sum_{j=0}^{\lfloor l/2\rfloor}
      \frac{(i/2)^j\xi^{l-2j}}{j!(l-2j)!}
      =\alpha^l\operatorname{He}_l(\xi/\alpha),\qquad \alpha=e^{-i\pi/4}.
\]
All lower parabolic orders vanish, so the quotient is analytic for bounded \(\xi\). Here \(\operatorname{He}_l\) is the monic Hermite polynomial for the standard normal weight. Its roots are real and simple, by orthogonality against every polynomial of lower degree, and its parity is that of \(l\). Thus the nonzero roots of \(P_l\) and its conjugate polynomial lie on perpendicular lines and are disjoint. [Hermite polynomial formulas](https://dlmf.nist.gov/18.5) · [Zeros of orthogonal polynomials](https://dlmf.nist.gov/18.2.vi)

Each root continues to an analytic function \(\xi_j(z)\) by the implicit function theorem. These give all \(l\) roots near \(Y_0\) for every small nonzero \(z\): the argument principle on a fixed small circle about \(Y_0\) gives exactly \(l\) of them, counted with multiplicity, and these \(l\) branches are distinct. The same holds for \(V^*\). Hence a simultaneous complex root at \(t=t_0+z^2\ne t_0\) sufficiently near the point must come from the central roots of both polynomials, available only for odd \(l\). Each central displacement \(x(z)=z\xi_0(z)\) is \(O(z^2)\), and it is the unique root displacement of order \(o(z)\). Since \(z\) and \(-z\) give the same time, this uniqueness implies \(x(z)=x(-z)\). It is therefore an analytic function \(b(h)\) of \(h=z^2\). The central displacement for \(V^*\) is \(b^*(h)=\overline{b(\bar h)}\).

There are only two possibilities. If these analytic functions differ, or if \(l\) is even, the simultaneous zero of \(V,V^*\) is isolated even in two complex variables. If they coincide, \(b(h)\) is real for real \(h\), and \(Y=Y_0+b(t-t_0)\) gives a real zero curve extending to both sides of \(t_0\). The latter possibility never occurs here. Otherwise fix a positive time before a point on such a curve. The nonisolated real zeros at or after that time form a nonempty compact set (the derived set of the real zero set is relatively closed). At a point of largest time in this set the local dichotomy forces a real zero curve continuing to later times. This contradicts maximality.

## Why collapse of a short physical wall is also impossible

At the limiting real zero choose a small fixed complex \(Y\)-circle centered at \(Y_0\) which encloses just that root on the slice \(t=t_0\). Choose a small open real interval \(I\ni t_0\) so neither \(V\) nor \(V^*\) vanishes on the circle there, also on the interval closure. Shrink the cylinder so their only simultaneous complex zero in it is \((t_0,Y_0)\). Uniform convergence on a slightly larger cylinder gives the same contour nonvanishing for \(V_m,V_m^*\), and the contour encloses exactly \(l\) roots of each throughout \(I\), for large \(m\). Here \(V_m^*(t,Y)=\overline{V_m(t,\bar Y)}\) for real \(t\).

For each \(m\), form the two monic degree-\(l\) polynomials whose roots are those enclosed roots. Their coefficients are real-analytic functions of real \(t\in I\): the argument principle expresses the power sums as integrals of \(Y^j(\partial_Y V_m)/V_m\), followed by Newton's identities, and likewise for \(V_m^*\). For clarity about analyticity, at any fixed finite \(m\) the Hankel series also extends to a complex neighborhood of every compact real-radius/complex-angle contour used here. On a small neighborhood use the analytic finite orders and the adjacent-order recurrence for the remainder, starting with a bound on orders \(m,m+1\). The successive majorant ratio is at most \(e^{|\Im\theta|}(c/(n+1)+2c/|r|)<1\) in a slightly enlarged neighborhood. This proves local normal convergence, including when \(\theta=Y/(tm)\) varies with complex \(t\). No uniform complex-time neighborhood in \(m\) is needed.

The resultant of these polynomials is real analytic in \(t\). At a nonisolated physical zero in the interior of this cylinder it vanishes at infinitely many distinct real times accumulating there. Each time slice has only \(l\) roots in the circle. The resultant must vanish identically on \(I\). Fix any \(t_1\in I\setminus\{t_0\}\). There are no simultaneous roots of the two limiting functions in the closed circle there. Uniform convergence gives the same for the approximants (take the positive minimum of \(|V|+|V^*|\) on that compact slice). This contradicts the identically vanishing resultant.

We have ruled out nonisolated native zeros on every fixed annulus at scale \(m^2\). Exterior to such an annulus the original explicit guard already excludes all zeros. At large \(m\) the entire open exterior \(r>\eta m^2\) is consequently connected after deleting its locally finite isolated zeros. Its nonzero points belong to the common unbounded chamber. Every competing solid interior and every bounded chamber of every candidate is disjoint from that common chamber; their open subsets cannot consist of isolated points of the native field. This proves the improved enclosure. Taking the supremal scaled radius over all natives of size at most \(A\) gives the asserted uniform little-o by the sequence argument. For bounded \(A\) use the explicit estimate.

The common hidden set can also contain isolated zeros farther away. They have area zero. Its area is therefore controlled by the line-current or radial-current bound \(O(m^2+mG')\) using any improved enclosing radius \(G'\) for the solids and bounded chambers. With \(G'=o(m^2)\) this gives \(k^2|H_F|=o(A^6)\) and \(\log_2 L=o(A^6)\) again. [Current estimate](194-current-area.md)

This proof gives no explicit rate for the radius improvement. It excludes one scale of possible walls. A chamber at smaller distances, including one close to the true obstacle, could still support a distinct matching candidate.
