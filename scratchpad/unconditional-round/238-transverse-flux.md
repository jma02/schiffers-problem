# A power saving for the full planar list from zero transverse flux

Let the true sound-soft obstacle of one prescribed traveling plane wave fit in a disk of radius \(R_{\rm nat}\). In the usual planar class with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls, put \(A=\max(1,kR_{\rm nat})\). Let \(H_F\) be the complement of the common unbounded nonzero chamber, and let \(L\) count **all** obstacles giving the same far field. There is an absolute constant such that
\[
              k^2|H_F|+\log_2 L\le C A^{6-1/32}.                    \tag{1}
\]
There is no bound on the number, shape, or individual size of the rival components. The earlier estimate was \(O(A^6/\log(2+A))\). One can test a vertical crossing of a returning zero arc by comparing the stream values at its ends. Taking the current of a whole hidden room gives that same test on *every* transverse interval of the room, including when the true field and a rival have incompatible continuations there. [Returning arcs](234-alternate-pockets.md) · [Previous full-list bound](226-modulus-area.md)

Scale to \(k=1\), take the incident field \(e^{ix}\) and write \(U=e^{ix}+w\) for the native field in Cartesian coordinates \((x,y)\). Set \(V=e^{-ix}U\),
\[
 m=64\lceil(64A)^2\rceil,\quad \delta=1/64,\quad
 R=m^{2-\delta},\quad Y=m^{1+4\delta},\quad K=m^{10\delta}.
\]
Work for sufficiently large \(m\); the earlier sixth-power bound covers the bounded range. Constants below are absolute.

## Flux on each transverse interval

For each connected component \(G\) of \(\operatorname{int}H_F\), sum the native current \(J=\Im(\bar U\nabla U)\) restricted separately to each bounded native nonzero chamber in \(G\), extending all these restrictions by zero. The sum \(J_G\) is divergence free in the distributional sense. For an individual chamber this follows from the weak Dirichlet equation tested against its field times a real smooth multiplier. The disjoint restrictions may be summed by local absolute integrability. The resulting current is continuous: inside the native fluid away from \(U=0\) each nonzero point belongs to a single open chamber, and at a zero or at a soft wall the current tends to zero by local boundedness of the field gradient. On native material set it equal to zero. Its global stream function \(\nabla\Psi_G=(-(J_G)_y,(J_G)_x)\) is therefore \(C^1\). It is constant on the connected common unbounded chamber \(O_F\). Also \(\partial G\subset\overline{O_F}\), since the rooms are the components of the open set \(\mathbb R^2\setminus\overline{O_F}\). Thus every boundary point of \(G\) has this same stream value. [Chamber restriction, current, and geometry](../../finite_list_short.tex) · [Room boundaries](225-hidden-area.md)

For fixed \(x>A\), let \(I\) be any component interval of \(\{y:(x,y)\in G\}\). In this interval \(J_G=J\), including at the native field zeros. Its two finite endpoints belong to \(\partial G\). Hence
\[
 0=\int_I J_x\,dy=\int_I\left(|V|^2+\Im(\bar V V_x)\right)dy,
 \qquad \|V\|_{L^2(I)}\le\|V_x\|_{L^2(I)}.                         \tag{2}
\]
The separate identity on each interval will avoid losses from all the other pieces of the same slice.

## Complex bounds and one nonzero starting point

The all-size estimates give \(\sum |b_n|^2\le Cm\) for the outgoing Hankel coefficients and a guard \(G_0\le Bm^2\) with fixed \(B\). For \(r\ge R\) all interiors in \(H_F\) lie in the forward sector \(m|\theta|\le C m^{7\delta/2}\), with angles taken modulo \(2\pi\) about the incident direction. Indeed apply the quantitative angular localization with \(\eta=m^{-\delta}\): its normalized estimates hold for \(r\ge R/8\), its interval of length \(K_0/\eta\) in scaled angle fits the angular period, and \(\eta^{-7/2}=o(m)\). The constants in the phase-level argument are independent of \(\eta\). It follows that when \(R\le x\le G_0\) every room interval lies in \(|y|\le Y\) for large \(m\). Also the native chambers in \(\{x<R\}\) lie in \(r<2R\). [Quantitative cone and its scale hypotheses](192-logarithmic-area.md) · [Guard and tail](191-all-size-planar-list.md)

Uniformly at these real \(x\), \(V\) extends holomorphically to
\[
         |z-x|\le x/4,\qquad |u|\le100Y,\qquad
         |V(z,u)|\le\exp(Cm^{9\delta})\le e^K.                     \tag{3}
\]
For sufficiently large \(m\), \(Y/x=o(1)\). Write \(r=z\sqrt{1+(u/z)^2}\) and \(\theta=\arctan(u/z)\) using the branches near 1 and 0. Then \(\Re r\ge x/2\), \(|r-z|\le CY^2/x\), and \(|\Im\theta|\le CY/x\). In the outgoing terms of \(V\) factor out \(e^{i(r-z)}/\sqrt r\). The normalized Hankel estimate
\[
 |\sqrt r\,e^{-ir}H^{(1)}_n(r)|\le C\exp(C(n^2+1)/|r|),\qquad \Re r>0,
\]
costs \(\exp(Cm^2/x)\) through orders \(m+1\). Low angular factors cost \(\exp(CmY/x)\). For the higher orders start the factorial coefficient bound and adjacent-order Hankel majorants of the all-size proof at \(m+1\); the initial scalar coefficient majorant is \(O(1+\|b\|_2)\). The successive majorant ratio including complex angle is at most \(e^{CY/x}(64A/(n+1)+128A/|r|)<1/2\) for large \(m\). The resulting locally normally convergent series has logarithmic bound \(C(\log m+m^2/x+mY/x+Y^2/x)\le C m^{9\delta}\). [Complex normalized Hankel bound](193-ray-count.md)

At each such \(x\) there is a \(y_*\in[2Y,3Y]\) with \(|V(x,y_*)|\ge1/2\). Indeed, on the circle of radius \(x\), Parseval gives angular mean \(|w|^2\le Cm/x\). Under \(y\mapsto\theta=\arctan(y/x)\) on this interval it gives \(\int |w(x,\theta)|^2dy\le Cm\) (polar arguments here), whereas \(Y/m\to\infty\). Choose an angle with modulus at most \(1/4\). Moving out at this fixed angle to Cartesian abscissa \(x\) changes the radius by \(O(Y^2/x)\). The real radial derivative of the dephased scattered wave satisfies \(|\partial_r(e^{-ir}w)|\le C m^{-2}(1+m^{7\delta/2})\) in the annulus, by the angular localization's differentiated Hankel bound. The change of dephased amplitude is therefore \(O(m^{-2+(25/2)\delta})=o(1)\), establishing the claim. [Real radial derivative](192-logarithmic-area.md)

Consequently \(y\mapsto V(x,y)\) has at most \(CK\) real zeros, counted with multiplicity, in \([-Y,Y]\). Also for \(0<\epsilon<1/4\),
\[
 |\{y\in[-Y,Y]: |V(x,y)|\le\epsilon\}|
          \le CY\exp[-c\log(1/\epsilon)/K].                         \tag{4}
\]
For Jensen center at \(y_*\), scale by \(5Y\), and use (3) on the scaled disk of radius 8. For the sublevel bound use the same disk, reverse the real coordinate so the target is in \([0,1]\), and apply the Jensen–Blaschke and real-polynomial estimate of (5) in the previous area proof to \(2V\). Enlarging constants absorbs this normalization. [One-variable sublevel proof](226-modulus-area.md)

## The Helmholtz equation recovers the longitudinal derivative on long intervals

Set \(J_0=\lceil m^{14\delta}\rceil\), \(n=\lceil m^{16\delta}\rceil\). There are absolute coefficients \(|c_j|\le C_0^j\) such that throughout the real rectangle under consideration
\[
 V_x=\sum_{j=1}^{J_0-1}c_j(-\partial_y^2)^jV+E,\qquad
                                   |E|\le e^{-J_0}.                 \tag{5}
\]
Indeed the exact equation is \(\partial_x(2i+\partial_x)V=-\partial_y^2V\). In a fixed complex neighborhood of zero, the polynomial \(s=t(2i+t)\) has an analytic inverse \(t=\sum_{j\ge1} c_j s^j\). The polynomial \(t-\sum_{j<J_0}c_j[t(2i+t)]^j\) vanishes to order \(J_0\) at zero, has degree at most \(2J_0\), and its coefficient sum is at most \(C_1^{J_0}\). Substituting \(t=\partial_x\) is exact for the finite polynomial. By (3), every longitudinal derivative of order \(J_0\le h\le 2J_0\) is bounded by \(e^K h!(4/x)^h\). Hence the residual is bounded by \(C_1^{J_0}e^K(8J_0/x)^{J_0}\le e^{-J_0}\). The estimate selects the slowly varying branch using analyticity of the outgoing field, while the differential identity itself is exact.

Fix \(x\). The Taylor polynomial \(P(y)\) of \(V(x,y)\) through degree \(n\) satisfies, for every \(|y|\le Y\) and \(0\le h\le 2J_0\),
\[
                 |\partial_y^h(V-P)|\le e^{-c n}.                  \tag{6}
\]
In fact Cauchy on \(|u|=20Y\) gives a bound \(Ce^K 5^{-n}\) for the tail on \(|u|\le4Y\). Cauchy again on a disk of radius \(Y\) adds at most \(h!/Y^h\le1\) in this range.

On any interval \(I\) of length \(\ell\), complex polynomials of degree at most \(n\) satisfy
\[
       \|P^{(h)}\|_{L^2(I)}
              \le (C n^3/\ell)^h\|P\|_{L^2(I)} .
\]
For the first derivative the sup norm Markov inequality gives \(2n^2\|P\|_\infty/\ell\). The sup norm controls at least half its value on a one-sided interval of length \(c\ell/n^2\) about a maximizing point, giving \(\|P\|_\infty\le C n\ell^{-1/2}\|P\|_2\); real projection in the phase of a derivative proves the same Markov bound for complex polynomials. Iterate the first derivative inequality. Thus if \(\ell\ge m^{50\delta}\), then \(D=Cn^3/\ell=o(1)\). In (5)–(6) the contribution of \(P\) is bounded by \(\sum_{j\ge1}(C_0D^2)^j\|P\|_2\le\tfrac14\|P\|_2\) for large \(m\). Errors from (6), even after multiplication by \(J_0 C_0^{J_0}\), are smaller than \(e^{-J_0}\sqrt\ell\). It follows that
\[
       \|V_x\|_{L^2(I)}\le\tfrac14\|V\|_{L^2(I)}
                               +3e^{-J_0}\sqrt\ell .
\]
If \(I\) is a room interval, (2) gives \(\|V\|_2\le4e^{-J_0}\sqrt\ell\). At least half the interval then has \(|V|\le e^{-J_0/2}\) for large \(m\). But (4) bounds its length by \(CY\exp(-cJ_0/K)=o(1)\), contradicting \(\ell\ge m^{50\delta}\). Thus **every room interval at such \(x\) has length less than \(m^{50\delta}\)**.

Both ends of each interval are native zeros, since at this abscissa they lie in native fluid on \(\partial G\subset\partial O_F\). Distinct intervals across all rooms have distinct left endpoints. There are at most \(CK\) of them on a slice. Outside the native material \(H_F\setminus\operatorname{int}H_F\) lies in the analytic native zero set and has zero area. Integration up to the guard gives
\[
              |H_F\cap\{x\ge R\}|\le C m^{2+60\delta}.              \tag{7}
\]

## The inner part costs \(O(mR)\)

Let \(D_b\) denote the union of all bounded native nonzero chambers, and restrict the native current to it. Outside the native material \(D_b\) equals \(H_F\) up to area zero. Take \(Q=4(m+1)\) and a radial cutoff \(\chi\) which is zero through \(Q\), one from \(2Q\) onwards, and has derivative \(O(1/Q)\). Test this divergence-free current with \(\chi(r)\min(x,R)\), cut off beyond the entire guard. The gradient on the inner transition is bounded by a constant. The transition costs \(O(m^2)\): on this annulus the planar integrals of \(|w|^2+|\nabla w|^2\) are \(O(m^2)\) by the circle Parseval estimate and an ordinary Helmholtz cutoff estimate. The plane contributes an area \(O(m^2)\). Thus on \(D'=D_b\cap\{r>2Q,\ x<R\}\), one has \(|\int_{D'}J_x|\le Cm^2\). By the cone estimate \(D'\subset B_{2R}\). On \(Q<r<2R\) the scattered mass and gradient energy are at most \(E=CmR\) by the same angular integration and cutoff. Expanding \(J_x\) into the unit incident current and the scattered contributions gives \(|D'|\le Cm^2+C\sqrt{|D'|E}+CE\). Absorbing the square root proves \(|H_F\cap\{x<R\}|\le C mR\), including the inner disk and the native material.

Since \(2+60\delta\le3-\delta\) at \(\delta=1/64\), (7) and the inner bound give \(|H_F|\le C m^{3-1/64}\) in the scaled plane. Rescale area by \(k^{-2}\) and use \(m=O(A^2)\). The comparison tree places at least \(\lceil\log_2 L\rceil\) bounded chambers of one matching candidate in the common hidden set, each of scaled area at least \(2\pi j_{0,1}^2\). This proves (1). The plane-wave incidence is fixed in the entire argument. A second matching obstacle at a specified size is still permitted by this bound.
