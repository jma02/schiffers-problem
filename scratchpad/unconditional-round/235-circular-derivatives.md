# Two circular derivatives see every bounded region between zero walls

Let \(U=e^{ikd\cdot x}+U^{sc}\) be the physical planar field of one sound-soft experiment. Let \(\Omega\) be a bounded connected fluid region enclosed by finitely many disjoint \(C^1\) Jordan curves on which \(U=0\). It can be a detached pocket or the annulus between strictly nested matching obstacles. Assume \(U\) is \(C^1\) up to these walls. The conclusions hold at every \(k>0\), with any number of holes, internal pressure zeros and any chamber eigenvalue index.

Write \(D_\pm=\partial_x\pm i\partial_y\), \(A=D_+U\), \(B=\overline{D_-U}\), \(P=D_+^2U\), \(Q=\overline{D_-^2U}\) and \(J=\Im(\bar U\nabla U)\). For **every** complex \(w\) off the unit circle, the region contains a point satisfying the two measured-jet tests
\[
             A-wB=0,\qquad |P-wQ|\le k^2|U-w\bar U|.                 \tag{1}
\]
The point must be interior. For \(w=\infty\) take the limiting test with \(B,Q,\bar U\). For fixed finite \(w\) off the unit circle all witnesses are confined to a bounded part of the physical exterior. The outgoing \(C^1\) asymptotic gives \(|A-wB|\ge k\,|1-|w||-O((1+|w|)r^{-1/2})\).

Suppose the complex gradient never vanishes simultaneously in the interior, meaning \((U_x,U_y)\ne(0,0)\) there. Then the measurable map
\[
                         M=[A:B]\ \in\mathbb C\mathbb P^1
\]
takes every value off the unit circle. Almost every such value has a **positively oriented** preimage. With the sphere normalized to area \(4\pi\), write \(\mathcal K\) for its signed area density pulled back by \(M\). In particular
\[
     \boxed{\displaystyle
         4\pi\ \le\ \int_\Omega [\mathcal K]_+\,dx
             \ \le\ k^4\int_\Omega\frac{|J|^2}{|\nabla U|^4}\,dx .}       \tag{2}
\]
The last test uses just pressure and first derivatives. If the gradient is also nonvanishing on the walls and \(\Omega\) has \(h\) holes, the negative spherical area is at least \(4\pi h\). A nested annulus therefore requires at least \(8\pi\) of unsigned area, even if it has no pressure vortices. These bounds add on pairwise disjoint regions of the same field. They complement the winding tests on pressure and on the phase-stream map. [Chamber winding](../winding-on-small-level-contours-and-the-finite-list.md) · [Phase and stream degree](../finite-chamber-stream-degree.md)

## Why both circular derivatives vanish

Take \(|\eta|<1\) and \(V=U+\eta\bar U\). This is an invertible real change of the two physical quadratures and still solves Helmholtz. For the counterclockwise quarter-turn \(R\), let \(\nabla H=R\Im(\bar V\nabla V)\). Divergence of the current vanishes. Its zero normal flux on each zero wall gives zero periods, so \(H\) is single-valued, extends continuously to each wall and is constant there. It is the stream of \(U\) times \(1-|\eta|^2\), up to a constant. The two real functions
\[
 F_\pm=\tfrac12|V|^2\pm H
\]
satisfy
\[
       D_\pm F_\pm=\bar V D_\pm V,\qquad
       \Delta F_\pm=|D_\pm V|^2-k^2|V|^2.                            \tag{3}
\]
Each \(F_\pm\) attains a maximum strictly above all of its boundary values. Pick a boundary component at the maximal value for that sign. It has a point with nonzero conormal \(q=\partial_\nu V\). Otherwise the zero Cauchy data on a full wall patch permit extension by zero across it as a weak Helmholtz solution, contradicting unique continuation. Along a short inward normal segment of length \(t\) from that point, \(|V|^2=t^2|q|^2+o(t^2)\). Its tangential gradient in the fixed wall tangent direction tends to zero, so the normal derivative of the stream is \(o(t)\), giving \(H-H_{\rm wall}=o(t^2)\). Thus \(F_\pm\) exceeds its boundary maximum at an interior point.

At an interior maximum of \(F_\pm\), equation (3) forces \(D_\pm V=0\). When \(V\ne0\) this follows from the gradient, and when \(V=0\) it follows from the Laplacian. For \(|w|<1\) take \(\eta=-w\) and \(F_+\). For \(|w|>1\) take \(\eta=-1/\bar w\) and \(F_-\), so \(\overline{D_-V}=-(A-wB)/w\). These choices also prove the first part of (1) at \(w=0,\infty\).

Put \(\Phi=A-wB\). The real Jacobian identity for complex-valued functions and the Helmholtz equation give
\[
         4\det D\Phi=|D_-\Phi|^2-|D_+\Phi|^2
                   =k^4|U-w\bar U|^2-|P-wQ|^2.                      \tag{4}
\]
At a maximizing point with \(V\ne0\), the real gradient of \(F_\pm\), written as a complex number, is a nonzero complex factor times \(\Phi\) near the point. The factor is \(\bar V\) or \(-V/w\). Its derivative multiplied by \(\Phi\) drops out at the point. Thus the semidefinite Hessian gives \(\det D\Phi\ge0\).

Here are the details if \(V=0\) at the maximum of \(F_+\); conjugation interchanges the two signs. In a centered coordinate \(z=x+iy\), the first nonzero term of \(V\) is \(a z^n+b\bar z^n\). If \(b\ne0\), \(|D_+V|^2\) has a strictly positive uniform leading term of order \(2n-2\), dominating \(k^2|V|^2\). This contradicts a local maximum by (3) and the strong maximum principle. Hence \(b=0\). For \(n\ge2\) this also gives \(D_+^2V=0\) at the maximum. For \(n=1\), the quadratic Taylor term is \(c z^2+e\bar z^2\), since \(\Delta V=0\) there. If \(e\ne0\), the leading term of \(D_+F_+\) is \(4\bar a e\bar z^2\). Its real potential has a nonzero homogeneous cubic term, impossible at a local maximum. Again \(D_+^2V=0\). This proves (1) including both vanishing pressure and simultaneous vanishing of its gradient.

## Spherical area and the signed counts

Off \(B=0\) use the chart \(M=A/B\). At a root of \(\Phi\), \(\det DM=\det D\Phi/|B|^2\). When the gradient of \(U\) is nonvanishing, the reciprocal chart covers \(B=0\). Consequently (1) gives a positive preimage for every regular target off the equator. Regular targets have full area by Sard's theorem. Ordinary changes of variables on countably many inverse charts and nonnegative integration give the first inequality in (2).

The sphere's area element in the complex chart is \(4\,du\,dv/(1+|w|^2)^2\). Substitution in (4) gives the explicit density
\[
 \mathcal K=\frac{k^4|UB-A\bar U|^2-|PB-AQ|^2}{(|A|^2+|B|^2)^2}
           =\frac{4k^4|J|^2-|PB-AQ|^2}{4|\nabla U|^4}.             \tag{5}
\]
The homogeneous expression covers both charts. Its positive part gives the second inequality in (2).

Suppose now that the gradient does not vanish on the closure. Orient each Jordan wall counterclockwise about its own bounded side, and use that side's outward unit normal \(\nu\) to define \(q=\partial_\nu U\). Its nonzero boundary phase has a winding integer. Let \(W\) be the outer wall's winding minus the sum on the inner walls and let \(\chi=1-h\). On each wall,
\[
                  \Phi=(\nu_x+i\nu_y)(q-w\bar q).
\]
The normal has winding one. The winding of the second factor is that of \(q\) for \(|w|<1\), and its negative for \(|w|>1\), by homotopy avoiding zero. Thus the signed preimage counts on the two open hemispheres respectively are
\[
                         d_{\rm in}=\chi+W,\qquad d_{\rm out}=\chi-W .    \tag{6}
\]
At every regular target they are the ordinary Brouwer degrees of \(\Phi\) at zero. The roots lie away from the region boundary, and multiplication by \(B\) preserves the sign there. At least one positive preimage exists on each hemisphere. Thus the integrated negative area is bounded below by \(2\pi(1-d_{\rm in})+2\pi(1-d_{\rm out})=4\pi h\). If the unsigned area is finite, the signed area is exactly \(4\pi\chi\). In an annulus with equal inner and outer conormal windings **each** regular off-equator target has both a positive and a negative preimage. When \(W\) is known, the positive multiplicity at a regular target is at least \(\max(1,d)\) and its negative multiplicity at least \(\max(0,1-d)\) with \(d\) from (6).

The gradient-zero exception in (2) can also be localized. Interior common zeros of \(U_x,U_y\) form a discrete set: a non-discrete real-analytic zero set would contain an analytic arc, along which \(U\) is constant and its gradient zero. A nontrivial real phase projection then has zero Cauchy data on the arc, contradicting continuation to the prescribed traveling plane. At an interior stationary point \(p\) with \(U(p)\ne0\), (1) restricts the exceptional targets to the closed cap
\[
        S_p=\{w:\ |P(p)-wQ(p)|\le k^2|U(p)-w\bar U(p)|\}
\]
on the sphere, permitting a degenerate cap or the full sphere. At a zero-pressure stationary point with leading term \(a z^n+b\bar z^n\), the preceding maximum argument permits only \(w=b/\bar a\) in projective coordinates, since the antiholomorphic term for the relevant changed basis must vanish. These exceptional targets have zero total area. For the punctured region with the stationary points removed, the always-valid correction is therefore
\[
         4\pi\ \le\ \int_{\Omega\setminus\{\nabla U=0\}}[\mathcal K]_+\,dx
                  +\operatorname{area}_{S^2}\left(\bigcup_{p:\ \nabla U(p)=0,\ U(p)\ne0}S_p\right). \tag{7}
\]
This follows by applying the regular-value argument to the complement of the union of caps.

## Bounded nonzero chambers of an arbitrary matching field

Let \(C\) be **any** bounded connected component of \(\{U\ne0\}\) in the native fluid. Its topology and the number of its ends can be arbitrary. Assume the conormal is nonzero on the native wall points of \(\partial C\), or the native pressure extends analytically across those points. Use the native stream in the entire physical exterior. It is single-valued because the flux on each native wall is zero. Maximize each \(F_\pm\) on the compact closure of \(C\).

At a frontier point on a native wall with nonzero conormal, division by a transverse distance in a wall graph chart gives a nonzero continuous limit. Thus all nearby fluid on that side is nonzero and belongs to \(C\). The inward collar estimate excludes a frontier maximum there. At a nonisolated pressure zero in a full analytic neighborhood, the first homogeneous term of \(V\) is \(a z^n+b\bar z^n\) with \(|a|=|b|\ne0\), since otherwise it has no zero directions. This leading term has constant phase modulo \(\pi\). Its current is identically zero, so \(H-H(p)=o(r^{2n})\) while \(|V|^2\) has strictly positive leading term on each open sector away from its nodal rays. At least one such sector belongs locally to \(C\): the nonisolated common zero set is a union of branches of a real quadrature's analytic nodal graph, whose branches have distinct tangent lines. This works on the fluid side of an analytically continued native wall as well. Hence \(F_\pm\) increases somewhere into \(C\) from every such frontier point. [Planar nodal expansion and branches](../../Schiffer_Ansh/scratchpad/nodal-marker-regularity.md)

A remaining free-frontier maximum is an isolated pressure zero, whose punctured ball belongs to \(C\). It is an ambient local maximum. The expansion following (4) permits only one target per such isolated zero, and there are at most countably many. Thus (7) applies to \(C\), with its cap union taken only over interior stationary points. If \(\nabla U\ne0\) throughout \(C\), both inequalities in (2) follow on the open chamber.

There is a finite root-count version requiring no evaluation of a spherical integral. Suppose all native wall conormals are nonzero and fix **one** \(w\) with \(|w|\ne1\) for which all fluid roots of \(\Phi=A-wB\) are simple. There are finitely many, since the wall trace is nonzero and the far-field lower bound confines them to a compact set. A frontier maximum at an isolated pressure zero would give \(\det D\Phi=0\) by (4) and (1). Thus **each bounded nonzero chamber contains a different positive root**. If \(N\) is the total root count, \(m\) the number of native Jordan walls, and \(W_D\) the sum of their counterclockwise conormal windings, then
\[
 b(D)\le N_+=\begin{cases}
 (N-m-W_D)/2,& |w|<1,\\
 (N-m+W_D)/2,& |w|>1 .
 \end{cases}                                                        \tag{8}
\]
Indeed the large-circle winding of \(\Phi\) is zero: the dominant traveling exponential has zero degree, and dominates the other exponential and the outgoing remainders there. Subtract the native wall degrees as in (6) to get \(N_+-N_-\). The case \(w=0\) uses just \(D_+U\).

If a rival has material outside the native solid, at least one native bounded nonzero chamber lies in their filled union. A vanishing right-hand side in (8) therefore forces every matching rival to be contained in the native solid. The same conclusion holds when the measured hidden fluid has no interior common gradient zeros, its native wall meets the frontier condition above, and its first-derivative integral in (2) is below \(4\pi\). Applying the test to each of two proposed generators excludes a distinct pair. [Relation between hidden chambers and protruding rivals](../winding-on-small-level-contours-and-the-finite-list.md) · [Measured hidden region](225-hidden-area.md)

## A vortex-free annulus with zero signed degree

As a check, consider the exact interior Helmholtz eigenpair \(U=J_1(r)e^{i\theta}\) between the first two positive zeros of \(J_1\), at \(k=1\). This region contains neither a pressure zero nor a simultaneous gradient zero. The two conormal windings are both one. With \(f=J_1\) and \(g=rf'/f\),
\[
                    M=e^{2i\theta}\frac{g-1}{g+1}.
\]
The Bessel equation gives \(g'=(1-g^2)/r-r<0\) throughout this annulus, where \(r>1\); \(g\) decreases from \(+\infty\) to \(-\infty\). For every \(0<|w|<1\) or \(1<|w|<\infty\), the radial modulus attains \(|w|\) once with positive and once with negative derivative. The double angle gives exactly two preimages of each sign. The positive and negative area contributions are each \(8\pi\), with signed difference zero. This example satisfies the interior equations; continuation to a traveling plane plus outgoing scattering is the additional condition for a physical collision. The new tests exclude a proposed region as soon as a target has no witness in (1), or its measured budget falls below (2) or (7). They leave open regions meeting all of those tests.
