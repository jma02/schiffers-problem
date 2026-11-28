# Common Green responses at a nested one-wave pair

Let \(n\ge2\), \(k>0\), and let \(K\Subset W^\circ\) be bounded closed sound-soft solids with \(C^2\) boundaries and connected exteriors \(E_K,E_W\). Assume \(C=W^\circ\setminus K\) is connected. Suppose the far fields of the two obstacles coincide for the prescribed plane \(p_d(x)=e^{ikd\cdot x}\), \(d\in S^{n-1}\). Write \(h=\dim_{\mathbb C}\ker(-\Delta_C^{\rm Dir}-k^2)\). The following consequence of this one-wave hypothesis bounds the number of independent exterior sources for which the two calculated Green responses can agree.

## A dimension bound for exterior sources

Write \(L=-\Delta-k^2\) and let \(L\Phi^+=\delta_0\), with the outgoing radiation condition. Take a compact \(S\Subset E_W\) such that \(E_W\setminus S\) is connected. For a complex distribution \(\mu\) supported in \(S\), let \(v_D[\mu]\) be its outgoing total field in \(E_D\) with zero Dirichlet trace. Its incident field is \(\Phi^+*\mu\). Define \(V_S\) by equality of the two far fields of \(v_K[\mu]\) and \(v_W[\mu]\). Equivalently, the two scattered fields agree, since the direct term is common. Let \(Z_S\) be the sources whose *free* outgoing far field vanishes. Then

\[
 Z_S=L\mathcal E'_S,\qquad Z_S\subset V_S,\qquad
 2+2\dim_{\mathbb C}(V_S/Z_S)\le h,                    \tag{1}
\]

where \(\mathcal E'_S\) denotes distributions supported in \(S\).

**Proof.** Both \(E_K\setminus S\) and \(\mathbb R^n\setminus S\) are connected. Indeed \(S\) has positive distance from \(W\). The connected shell joins the exterior side of every outer wall through its free collar, and adjoining the interior of \(K\) also joins across collars disjoint from \(S\). Equivalently, a point inside \(W\) can reach \(E_W\) at its first passage across \(\partial W\), clear of \(S\), using a path in \(E_K\) if the starting point is outside \(K\). Rellich uniqueness and interior unique continuation therefore make the free outgoing potential of a source in \(Z_S\) vanish off \(S\). Applying \(L\) to that potential proves \(Z_S\subset L\mathcal E'_S\). The reverse inclusion follows by outgoing uniqueness. In particular its free potential already satisfies both obstacle boundary conditions, proving \(Z_S\subset V_S\). Equivalently, \(Z_S\) is the kernel of \(\mu\mapsto\widehat\mu(k\theta)\) on the real unit sphere, by the free outgoing far-field formula.

Let \(U\) be the plane-wave total field for \(K\). Its restriction to the shell vanishes on \(\partial C\), since it agrees with the total for \(W\) on \(E_W\). For \(\mu\in V_S\), the difference \(v_K[\mu]-v_W[\mu]\) is smooth across \(S\) in \(E_W\), as its two incident fields cancel. Rellich and continuation give equality throughout \(E_W\). Thus \(v_K[\mu]|_C\) is also a shell Dirichlet eigenfunction. The conjugate of each such eigenfunction is another eigenfunction because the operator and the boundary condition are real.

Choose finitely many \(\mu_j\in V_S\) independent modulo \(Z_S\). A complex linear relation on \(C\) among

\[
 U,\quad \bar U,\quad v_K[\mu_j],\quad \overline{v_K[\mu_j]}
\]

continues throughout \(E_K\setminus S\). At infinity the only nondecaying terms are the two plane waves \(p_d,p_{-d}\). Restriction to \(x=td\) and averaging the squared modulus as \(t\to\infty\) kills both of their coefficients. The remaining outgoing combination then equals a purely incoming field outside a ball. An exterior Helmholtz field that satisfies both radiation conditions is zero there, by the radial Hankel expansion (or the two radiation conditions and Rellich). Thus the outgoing and incoming combinations vanish separately. Continue the outgoing combination in \(E_K\setminus S\). Extension by zero through \(K\) gives an outgoing solution on all of \(\mathbb R^n\), supported in \(S\), for the same combined source. This source belongs to \(Z_S\), so the independence of the source classes forces all its coefficients to vanish. Conjugation gives the same conclusion for the incoming combination. Counting these independent shell eigenfunctions gives (1).

The support condition matters. If an annulus surrounds \(W\), choose a cutoff equal to one near \(W\) and zero outside the annulus's outer rim. Splice \(p_d\) on the inside to any outgoing multipole about a point of \(K^\circ\) on the outside. Applying \(L\) gives a source supported in the annulus. Its incident trace on both walls is \(p_d\), so it has coincident scattered fields, while its free far field can range over infinitely many independent multipoles.

## Point sources and their derivatives

Let \(G_D^+(x,y)\) be the outgoing total Green function of \(D\) and set \(H=G_K^+-G_W^+\). The free singularity cancels. For \(y\in E_W\), denote by \(T(y)\) either the relative far field \(H^\infty(\theta,y)\) restricted to a nonempty open receiver aperture, or the relative near field \(H(x,y)\) restricted to a nonempty open receiver set in \(E_W\). The kernel of either observation, including on finite source jets, is exactly equality of the complete far fields. This follows from angular analyticity in the first case and outgoing uniqueness and continuation in the second. Both observations depend real analytically on \(y\) locally. For example the scattered Green fields are obtained from boundary data \(-\Phi^+(\cdot-y)\), analytic in \(y\) away from the walls, by the continuous exterior solution operator. This also gives smoothness of the relative near field at \(x=y\).

At a point \(y\), represent a multipole by the polynomial \(P(\xi)\) for which its Fourier transform is \(e^{-iy\cdot\xi}P(\xi)\). Its class modulo free silence belongs to

\[
 \mathcal P_y=\mathbb C[\xi_1,\ldots,\xi_n]/(|\xi|^2-k^2).
\]

Indeed any distribution supported at one point is a finite sum of derivatives of its point mass, and the identity \(Z_{\{y\}}=L\mathcal E'_{\{y\}}\) gives precisely this ideal. At finitely many distinct points the quotient is the direct sum of the individual quotients, since a distribution supported on their union splits into distributions at the separate sites and \(L\) preserves each support. Denote the dimension of the returning classes in \(\mathcal P_y\) by \(r_y\). Removing a finite set of points from a connected open set in dimension \(n\ge2\) preserves connectedness. Apply (1) to their union and put \(q=\lfloor(h-2)/2\rfloor\). Then

\[
 \sum_{y\in E_W}r_y\le q.                                      \tag{2}
\]

The sum is the supremum over finite sets. More generally the entire kernel on the algebraic direct sum of all point-multipole spaces, allowing cancellations between sites, has dimension at most \(q\). Indeed any finite independent family of classes in this kernel has support in a common finite set. In particular, if \(h\in\{2,3\}\), every nonzero finite array of exterior multipoles modulo free silence gives different calculated responses for the two obstacles.

## Quantitative separation near an exceptional monopole

Let \(Y=\{y\in E_W:T(y)=0\}\). Every returning monopole consumes one dimension in (2), so \(Y\) has at most \(q\) points. For each \(y\in Y\) there is an integer \(1\le a_y\le r_y\), a finite receiver set \(B_y\) in the chosen aperture or receiver region, and \(c_y,\epsilon_y>0\) such that

\[
 \max_{b\in B_y}|T(y+z)(b)|\ge c_y|z|^{a_y}
       \qquad(0<|z|<\epsilon_y).                               \tag{3}
\]

**Proof.** Filter \(\mathcal P_y\) by the images \(P_j\) of polynomials of degree at most \(j\), with \(P_{-1}=0\). Write \(A\) for the response of a point multipole at this fixed \(y\). The dimension of \(\ker(A|_{P_j})\) increases at grade zero since the monopole returns, and its eventual value is \(r_y\). At some grade \(a=a_y\in\{1,\ldots,r_y\}\) there is no increase. Consequently \(P_a/P_{a-1}\to AP_a/AP_{a-1}\) is injective. Choose finitely many receiver evaluations giving an injective map on \(AP_a\). Such a choice exists because whenever a nonzero subspace remains, some function in it has a nonzero evaluation. Let \(Q\) be orthogonal projection in this finite receiver space onto the orthogonal complement of the evaluated \(AP_{a-1}\).

For a real unit vector \(v\), the derivative \((v\cdot\nabla_y)^a\delta_y\) has top Fourier symbol \((-iv\cdot\xi)^a\). Its class in \(P_a/P_{a-1}\) is nonzero. Otherwise the homogeneous polynomial \((v\cdot\xi)^a\) would be divisible by \(\sum_i\xi_i^2\). Evaluating at \(\xi=v+iw\), with \(w\perp v\) real and unit, disproves divisibility. The injectivity above and compactness of the real unit sphere now give a uniform positive lower bound on the norm of the projected, evaluated \(a\)-th directional derivative of \(T\). Project the Taylor expansion of \(T(y+tv)\). All earlier coefficients lie in \(AP_{a-1}\) and disappear. The leading coefficient, including the factor \(1/a!\), is bounded below, and the remainder is \(O(t^{a+1})\) uniformly over \(v\). Equivalence of norms in the finite receiver space proves (3).

For \(h\in\{4,5\}\), an exceptional monopole, if present, is unique and the lower bound is linear in its displacement. On any fixed compact \(D\Subset E_W\), one may use a single finite receiver set for all points. Take the union of the sets in (3) for the exceptional points of \(D\). On the compact remainder outside their small neighborhoods, each source has a nonzero response at some receiver. Continuity and a finite subcover supply the other receivers and a uniform positive lower bound. The estimates concern the two proposed backgrounds. Their Green responses are additional calculated quantities, and the original plane-wave column alone is consistent with the dimension bound even at \(h=2\).

There is a consequence for the same incidence if both obstacles are modified by adding a common small sound-soft ball centered at \(y\). The difference of the modified far-field columns, divided by the leading small-ball capacity factor, tends to \(-U(y)H^\infty(\theta,y)\). Thus among all centers with \(U(y)\ne0\), at most \(q\) can have an identically zero leading difference. For \(h=2\) or \(3\), every such center separates the modified obstacles at some receiver in any prescribed open aperture for every sufficiently small ball. [Small-ball variation with the total Green function, Section 1](../Schiffer_Ansh/scratchpad/common-exterior-probe-transfer.md)
