# A second obstacle requires slow phase advance on straight segments longer than half a wavelength

Fix one traveling plane at wavenumber \(k\) in dimension \(n\ge2\). If two distinct compact regular closed sound-soft solids with connected exterior give its full complex far field, at least one candidate has a bounded connected component \(C\) of its nonzero total pressure. Call this a chamber. Its real and imaginary pressures are independent Dirichlet eigenfunctions at \(k^2\). The following constraint applies to that single chamber in every direction at every obstacle size. It also counts the disjoint chambers forced by a long smooth list. [Chamber reduction](../one-chamber-nested-reduction.md) · [Finite-list witness](../../finite_list_short.tex)

**Take any direction \(e\) and any clock angle \(\alpha\).** Somewhere inside \(C\), a straight segment parallel to \(e\) and longer than \(\pi/k\) has \(\Re(e^{-i\alpha}U)>0\) throughout. A second such segment has \(\Re(e^{-i\alpha}U)<0\) throughout. There is a positive volume of starting positions for each sign. With \(e\) pointing along incidence, the incoming plane turns through more than \(\pi\) on these segments, while the total pressure stays in one open half-plane. Its continuously followed phase relative to the incident plane decreases between the endpoints by more than \(k\ell-\pi\) on a segment of length \(\ell\). The endpoints alone cannot detect full turns.

## How many starting positions each sign needs

Let \(Q\) be an orthogonal rectangular box enclosing the common hidden region, with one axis \(e\). Its other widths are \(w_2,\ldots,w_n\). Put
\[
 \lambda_\perp=\sum_{j=2}^n(\pi/w_j)^2,\qquad
 B_{n,k}=\left(\frac{\exp(1)k^2}{2\pi n}\right)^{n/2}.
\]
If \(k^2\le\lambda_\perp\), there is no chamber. Otherwise choose
\[
 \pi/k<\ell<L<\pi/\sqrt{k^2-\lambda_\perp}.
\]
For \(0\le\tau<1/\sqrt{|Q|}\), define
\[
 w=(1-\ell/L) B_{n,k}^{-1}
 \left[(1-\tau\sqrt{|Q|})^2\left(1+L^2\lambda_\perp/\pi^2\right)
                   -k^2L^2/\pi^2\right].
\]
This quantity is positive for all sufficiently small \(\tau\), including some strictly positive \(\tau\). For \(q=\Re(e^{-i\alpha}U)\), write \(q_+=\max(q,0)\), \(q_-=\max(-q,0)\) in \(C\). For **each** sign the set of starts \(x\) satisfying
\[
 [x,x+\ell e]\subset C,\qquad
 q_\pm(x+se)>\tau\|q_\pm\|_{L^2(C)}\quad(0\le s\le\ell)
 \tag{1}
\]
has \(n\)-dimensional volume at least \(w\). Both signs are present since \(q\) is orthogonal to the positive ground state of \(C\).

To prove it, extend \(\phi=q_\pm/\|q_\pm\|_2\) by zero. On its open sign set it is a normalized Dirichlet eigenfunction at \(k^2\), possibly on several components. This follows by restriction of the positive or negative part in \(H^1_0(C)\), or by positive truncation and the quasi-everywhere trace characterization. Testing the equation gives \(\|\nabla\phi\|_2^2=k^2\). The free heat kernel bounds the Dirichlet heat kernel on the sign set. Acting on \(\phi\) for time \(t/2\) and taking the squared row norm gives \(\|\phi\|_\infty^2\le e^{tk^2}(4\pi t)^{-n/2}\). Set \(t=n/(2k^2)\). [Dirichlet heat semigroup domination](https://arxiv.org/abs/1410.1816)

Put \(h=(\phi-\tau)_+\). Then \(\|h\|_2\ge1-\tau\sqrt{|Q|}\) and \(\|\nabla h\|_2\le k\). Transverse one-dimensional Dirichlet Poincaré inequalities in the box give \(\|\partial_e h\|_2^2\le k^2-\lambda_\perp\|h\|_2^2\). Applied to \(\phi\), this already excludes \(k^2\le\lambda_\perp\), since a nonzero compactly supported function has positive longitudinal derivative energy. On almost every line parallel to \(e\), each interval in the open superlevel has zero endpoint trace for \(h\). Indeed smooth compactly supported Dirichlet approximants of \(\phi\) on its sign set converge along a subsequence in one-dimensional \(H^1\) on almost every line. Their continuous slice limit agrees with the analytic values inside the sign set and vanishes at every point outside it. This deals also with walls of positive capacity and irregular boundary points.

The total squared mass of \(h\) on intervals of length at most \(L\) is at most \((L/\pi)^2\|\partial_e h\|_2^2\). Subtraction gives the bracket in the definition of \(w\) as a lower bound for its squared mass on longer intervals. Since \(h^2\le B_{n,k}\), their total volume is at least that bracket divided by \(B_{n,k}\). In an interval of length \(a>L\), the starts of a closed segment strictly inside it occupy length \(a-\ell\ge(1-\ell/L)a\). Integration over the lines proves (1).

For example, at \(k=1\) take a planar box of length 12 and transverse width 4. With \(\ell=4\), \(L=4.5\), and \(\tau=0.01/\sqrt{48}\), each sign requires more than \(0.08\) units of area of starting positions. In the incidence direction each of those segments loses more than \(4-\pi\) radians relative to the incident plane. On a positive segment the real scattered quadrature exceeds \(1/4\) wherever the incident quadrature is at most \(-1/4\). This occurs on more than \(0.35\) units of length for every initial phase, since \(4-\pi-2\arcsin(1/4)>0.35\). The negative sign gives the reversed inequality. These are necessary quantities for any proposed chamber in that box.

## Applying the straight segments to the full list

Let \(G\) be the open hidden region, the interior of the complement of the common unbounded nonzero chamber. Every bounded chamber lies in \(G\). For a start \(x\) with \([x,x+\ell e]\subset G\), consider any continuation of the measured germ that is nonzero along the whole segment. Follow a continuous real phase \(\theta\) there. Its oscillation is \(\max\theta-\min\theta\), independent of the initial lift. Put
\[
 a(x)=\sup_{\text{such continuations}}(1-\operatorname{osc}\theta/\pi)_+,
\]
taking zero when there is no such segment or continuation. One can bound \(a\) from above with more permissive continuations. Analytic branches reached by finite chains of rational balls form a countable atlas, and a branch with a compact nonzero segment persists on nearby parallel segments. In particular the envelope is measurable.

For one fixed branch on a segment, the fraction of clock angles for which its real quadrature stays strictly positive on the whole segment is \((1-\operatorname{osc}\theta/\pi)_+/2\). This follows by putting an interval of phase values inside a rotating open semicircle. Integrating (1) in the clock angle at \(\tau=0\) therefore gives at least \(2w\) for the integral of this branch's weight over starts in each chamber. Disjoint chambers have disjoint starting sets. If the usual smooth finite list has length \(L_F\), one candidate witnesses at least \(\lceil\log_2 L_F\rceil\) disjoint bounded chambers. Consequently
\[
     2w\lceil\log_2 L_F\rceil\ \le\int_G a(x)\,dx .
\]
The connected-candidate count uses \(L_c-1\) in place of \(\lceil\log_2 L_F\rceil\). Even among rough regular closed rivals, a right side below \(2w\) excludes a second candidate, since at least one chamber would be necessary. This test uses how the measured phase varies along extended segments. The earlier diameter and cross-section tests concern other geometric information. [Chamber diameter](../diameter-of-a-single-wave-ambiguity-chamber.md) · [Winding on incident lines](317-relative-current.md)

**An infinite rough list would share a whole segment.** Infinitely many regular closed candidates require infinitely many geometrically distinct bounded chambers, by the manuscript's countable chamber catalogue. Select one native field per distinct chamber. For every fixed clock and either sign, each chamber contributes a set of starts of volume at least \(w\) in (1), with its own normalization. In the bounded box the intersection of the decreasing tail unions of these sets still has volume at least \(w\). Every start in the intersection belongs to infinitely many of the selected sets. Thus infinitely many distinct chambers contain the *same closed segment*, with a common sign and strictly positive normalized margin throughout when \(\tau>0\). Their measured solution germs span pairwise distinct real two-planes at every point of that segment, because equal planes at a common nonzero point identify the two spatial chambers. The starts and chambers may depend on the clock, sign and direction. Finiteness already follows if no segment of the specified direction and length has this property. [Countable catalogue and chamber identification](../../finite-list/finite_list.tex#L553)

## The length threshold is sharp for a local doublet

Take a planar square of side \(s=\pi\sqrt5/k\). Write \(X=\pi x/s\) and \(Y=\pi y/s\) in its interior and put
\[
 U=\sin X\sin(2Y)+i\sin(2X)\sin Y .
\]
Both quadratures solve the Helmholtz equation. Only the center is a common interior zero, so the punctured square is a single nonzero chamber and the point removed has zero Dirichlet capacity. Take the horizontal direction and the imaginary quadrature. Its two sign sets are exactly the left and right half-squares. The supremum of lengths of strict horizontal segments of either sign is \(s/2=\pi/\sqrt{k^2-(\pi/s)^2}\), precisely our threshold. Below that length, the area of starts in each sign set is \(s(s/2-\ell)\). Thus even an exact two-dimensional eigenspace with a single bounded nonzero chamber permits no uniform increase of the threshold from these hypotheses alone. This is a local Helmholtz field. Whether a chamber with the required straight segments can occur for the prescribed scattering plane remains open. [Numerical and rational checks](320-straight-segments.py)

## A spectral test where infinitely many continuations coexist

There is a complementary conclusion that uses all three chamber modes and permits measurable sets of arbitrary shape. At \(x\in G\) let \(m(x)\) count the distinct real two-planes of nonzero continuations of the measured field, as in the manuscript. Put \(m=0\) in \(Q\setminus G\). If the rough list is infinite, then the space
\[
 X_S=\{v\in H^1_0(Q): v=0\text{ almost everywhere on }Q\setminus S\},
 \qquad S=\{x:m(x)=\infty\},
\]
has a three-dimensional subspace on which \(\int|\nabla v|^2\le k^2\int|v|^2\). In particular \(\lambda_3(X_S)>k^2\) certifies a finite list. Here the eigenvalues mean the variational minima in this supported space, with missing indices valued at infinity. The almost-everywhere convention matters for a measurable \(S\).

For a proof select infinitely many distinct spatial chambers \(C_j\). On each take three real orthonormal Dirichlet modes, the ground state and two modes at \(k^2\), extended by zero. Pass simultaneously to strong \(L^2(Q)\) and weak \(H^1_0(Q)\) limits, then to almost-everywhere convergence. The limits are still orthonormal and every real linear combination satisfies the stated energy inequality by lower semicontinuity. At any point in only finitely many \(C_j\) all three limits vanish almost everywhere there. Every point in infinitely many of them has infinitely many different germ planes, by chamber identification. This proves the criterion. For example, if \(S\) is contained up to a null set in a finite union of mutually separated closed planar squares, at \(k=1\) at most two of side \(4.6\) and the rest of side one, the list is finite. Dirichlet spectra on those squares add by disjointness and zero trace. Each large square has just one eigenvalue through one and each small square has none. Arbitrarily many small squares can make the volume test inconclusive. This example distinguishes the geometric criteria without assuming an infinite physical list realizes these sets.

A quantitative version applies before passing to an infinite sequence. Take any bounded nonnegative potential \(V\) in the box. Let \(\lambda_j(V)\) be the Dirichlet eigenvalues of \(-\Delta+V\) there, and write \(D(V)=\sum_{j=1}^3(\lambda_j(V)-k^2)_+\). The presence of \(p\) distinct bounded spatial chambers requires
\[
 pD(V)\ \le\ B_{n,k}\int_G V(x)\min(p,m(x))\,dx .
\]
In a chamber's orthonormal triple \(u_i\) let \(b_j\) be the ordered eigenvalues of the matrix \((\int V u_i u_j)\). Min–max on that trial space gives \(\lambda_j(V)\le k^2+b_j\). Its trace is \(\int V\sum_i|u_i|^2\). The diagonal eigenfunction expansion of the chamber heat kernel bounds the *sum* of the three squares by \(e^{tk^2}K_C(t,x,x)\le B_{n,k}\) at the time used above. Summing over chambers proves the inequality, even where they overlap. If the strict reverse inequality holds for a chosen \(p\), at most \(p-1\) distinct spatial chambers occur in the entire catalogue of actual candidates. Each candidate is determined by its subset, giving at most \(2^{p-1}\) candidates, or the manuscript's binomial improvement when the per-candidate chamber count is available.
