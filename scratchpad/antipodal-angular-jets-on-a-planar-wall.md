# Paired angular jets lose at most one real mode on a planar wall

Fix a nonempty bounded planar sound-soft obstacle with compact \(C^2\) wall and connected exterior, a wavenumber \(k>0\), and a unit vector \(d\). Consider real entire incident fields made from arbitrary finite angular derivatives of plane waves at \(d,-d\). The real vector space of these fields vanishing on the entire wall has dimension at most one, even when the angular orders are unbounded. Through order two the dimension is zero. If the wall has a curved real algebraic subarc it is zero at every order.

Consequently, suppose two distinct planar obstacles have identical far-field columns to orders \(a-1\) at \(d\) and \(b-1\) at \(-d\), with \(a,b\ge1\). On every nonempty connected discrepancy chamber of either obstacle the real Dirichlet multiplicity at \(k^2\) satisfies
\[
 h\ \ge\ 2(a+b)-\mathbf1_{\{\min(a,b)\ge4\}}.
\]
The deficit is zero at every order if either obstacle has a curved algebraic wall patch. Further matching jets of lengths \(c_j\) on mutually distinct unoriented axes disjoint from this axis, using one orientation on each, add \(2\sum_j c_j\) to the bound. These results hold for every size, nesting arrangement and spectral index. For example, a triple angular zero at both opposite directions requires twelve independent real modes on each discrepancy chamber. The earlier incidence-ideal bounds count jets at a selection disjoint from its reflected conjugate. [Complex collision ideal](complex-incidence-collision-ideal.md)

## A polynomial identity for two standing waves

Use physical coordinates \(x=td+se\), \(e\perp d\), \(|e|=1\). A real field supported in jets on these two directions is uniquely of the form
\[
 V_P=\Re(e^{ikt}P(t,s)),
\]
where \(P\) is a finite complex linear combination of the coefficients of
\[
 \exp\{ik[t(\cos u-1)+s\sin u]\}
\]
in powers of \(u\). Indeed conjugation interchanges the two incident points, and distributions supported there are independent. The coefficient of order \(j\) has a nonzero \(s^j\) term, so the angular coefficient representation at the positive point is also unique. Put \(P^\#(t,s)=\overline{P(\bar t,\bar s)}\).

Give \(s,t\) weights one and two. For \(P\) of actual angular order \(l\), normalize its top weighted polynomial, up to a nonzero scalar, to
\[
 H_l(t,s)=l![v^l]\exp\{sv+itv^2/(2k)\}
       =s^l+\frac{i\,l(l-1)}{2k}ts^{l-2}+\cdots .
\]
The second term is absent for \(l<2\). This follows by substituting \(v=iku\) in the terms of maximal weight at each order. Products multiply top weighted parts in the polynomial ring.

The only possible nonconstant common divisor of \(H_l,H_l^\#\) is \(s\), to power one when \(l\) is odd. In fact \(H_l(1,s)\) is a scaled probabilists' Hermite polynomial with scaling \(\sigma^2=-i/k\), by its generating function. Its simple real Hermite roots are scaled by \(\sigma\), whereas the roots for \(H_l^\#(1,s)\) lie on the conjugate line. These lines meet only at zero. Pairing nonzero Hermite roots \(\pm r\) factors \(H_l(t,s)\) into factors \(s^2+(i/k)r^2t\), with a single additional \(s\) for odd \(l\). The conjugate reverses the sign of \(i\) in these factors. [Hermite generating functions](https://dlmf.nist.gov/18.12) · [Zeros of orthogonal polynomials](https://dlmf.nist.gov/18.2.vi) · [Related single-direction jet argument](../Schiffer_Ansh/scratchpad/soft-herglotz-inner-wall-beams.md)

It follows that any common nonconstant factor of \(P,P^\#\) has weighted degree one and is affine in \(s\). Thus \(P\) cannot vanish on a nonflat real algebraic arc. Indeed its irreducible complex plane curve would then divide both \(P,P^\#\), by the identity theorem and the finiteness of intersections of coprime plane polynomials. The same arc cannot carry \(V_P=0\) for \(P\ne0\). On its complex curve this would give \(e^{2ikt}=-P^\#/P\) on an open set. The coordinate \(t\) is nonconstant on a curved arc. On the compact smooth normalization of the projective algebraic curve it is meromorphic with a pole. The identity extends off the poles, but the exponential has an essential singularity at that pole and the rational quotient is meromorphic.

Suppose \(V_P,V_Q\) vanish on the wall. Then \(PQ^\#-P^\#Q\) vanishes there as well. If this polynomial were nonzero, its zero set would contain the wall. A smooth bounded planar solid has a boundary subarc of nonzero curvature. Away from the finitely many singular points and crossings of the reduced algebraic curve, a smaller such arc follows one regular algebraic branch. The preceding exclusion therefore gives
\[
                         PQ^\#=P^\#Q
\]
as a polynomial identity.

Assume the two fields are real-linearly independent and let \(l,m\) be their orders. If \(l=m\), the \(s^{2l}\) coefficient of this identity makes the two leading coefficients real multiples. Subtract the corresponding real multiple to cancel the leading order of one polynomial. We now have two nonzero polynomials of orders \(l>m\) with the same identity. Their leading coefficients again have real ratio. In the top weighted degree \(l+m\), compare coefficients of \(ts^{l+m-2}\) using \(H_l,H_m\). This gives \(l(l-1)=m(m-1)\) when \(l+m\ge2\). The only possible different nonnegative orders are consequently 1 and 0, also covering \(l+m=1\). The order-zero standing wave has its entire real zero set on parallel lines and cannot vanish on a compact smooth wall. This proves the one-dimensional bound.

For order at most one, \(P(t,s)=As+B\). If \(P\) has a real root and \(A\ne0\), the zero set of \(V_P\) is a union of lines in the two coordinate directions. Any regular \(C^1\) arc therein has locally constant tangent direction, even at a crossing, so there is no closed regular wall component. If \(P\) never vanishes for real \(s\), then \(\partial_t V_P\ne0\) at each zero. The zero set is locally a graph \(t=t(s)\). A closed regular wall has an extremum of \(s\), giving a contradiction. The nonzero constant case follows directly.

## The quadratic jet has no closed smooth zero curve

For actual order two, absorb the phase of its nonzero leading coefficient into \(\vartheta=kt+\phi\) and translate \(s\) to eliminate its real linear term. Up to a real nonzero scale the field becomes
\[
 V=(s^2+A)\cos\vartheta-(\beta s+t/k+B)\sin\vartheta
\]
with real \(A,\beta,B\). Suppose a regular Jordan curve lies in its zeros, and project the bounded interior of the curve to the \(t\)-axis. This is an interval \((t_-,t_+)\). At each interior value of \(t\) its section has at least two distinct boundary points.

First take \(\beta\ne0\). Each pole of \(\tan\vartheta\) has exactly one zero on its vertical line, so none lies in the projection interval. A pole cannot be an endpoint either, since there \(\partial_s V=-\beta\sin\vartheta\ne0\) and the zero curve is a graph over \(t\). On the strip containing the interval use \(v=\tan\vartheta\). Completing the square gives
\[
 (s-\beta v/2)^2=D(v),\qquad
 D(v)=\beta^2v^2/4+v\arctan(v)/k^2+C v-A .
\]
The constant \(C\) accounts for the choice of strip. In its projection interior the curve needs \(D>0\). At its endpoints it needs \(D=0\), since for \(D>0\) each simple root is a graph over \(t\). This conflicts with \(D''(v)=\beta^2/2+2/[k^2(1+v^2)^2]>0\).

For \(\beta=0\) an ordinary pole has no zeros on its vertical line. The same convexity argument applies whenever the closed projection interval avoids the poles. There can be at most one exceptional pole \(t_0\), where \(t_0/k+B=0\). If it belongs to the closed projection interval, the interval lies between its two adjacent ordinary poles. On this double strip remove the vertical line factor to obtain the real analytic equation
\[
 s^2=E(t),\qquad
 E(t)=-\frac{\tau\cot\tau}{k^2}-A,\qquad \tau=k(t-t_0),\quad |\tau|<\pi ,
\]
using the removable value at \(\tau=0\). The proposed Jordan curve lies entirely in this reduced equation. Indeed outside \(t=t_0\) it does. On a vertical segment at \(t=t_0\) it could leave the line only at an intersection with the reduced zero set. At such an intersection with \(s\ne0\) the reduced curve is a graph over \(t\), transverse to the vertical line. At \(s=0\) one has \(E(t_0)=0\) and \(E(t)=(t-t_0)^2/3+O((t-t_0)^4)\), again giving only branches transverse to that line. Continuity of the tangent prevents a regular curve from changing between those branches and the vertical line. A Jordan curve cannot be contained in the line, proving the assertion. The reduced equation needs \(E=0\) at both projection endpoints and \(E>0\) inside. But \(E\) has a unique minimum at \(t_0\) and increases strictly with \(|t-t_0|\), since \(\tau-\sin\tau\cos\tau>0\) for \(0<\tau<\pi\). This settles order two.

## Charging every matched angular derivative on one chamber

Form the complex physical total fields for each of the \(a+b\) incident jet coefficients. Rellich uniqueness at each derivative and continuity from the common exterior put all their quadratures in the real Dirichlet eigenspace on each discrepancy chamber. The argument uses signed truncations to obtain \(H^1_0\) on irregular chambers. [Trace and independence on a discrepancy](complex-incidence-collision-ideal.md)

A relation \(\Re U_c=0\) among these quadratures propagates from one chamber to the whole connected physical exterior. Its incident part \(I_c\) must have \(\Re I_c=0\) identically, because a finite exponential polynomial decaying at real infinity vanishes identically by the mean-square argument on generic rays. Its scattered combination is then purely imaginary and outgoing, hence zero by the incoming and outgoing expansions. The map from relations to real incident fields \(-iI_c\) is injective by independence of the exponential jets. Every such field is transparent for both obstacles, since all its matched scattered derivatives coincide in the common exterior. The purely imaginary incident condition pairs conjugate coefficients at the two opposite nodes, using orders strictly below \(\min(a,b)\), and kills all coefficients at unpaired nodes. The previous dimension calculation gives the stated multiplicity.

## Finite lists of actual incident directions

For each fixed planar obstacle \(K\), positive \(k\) and integer \(r\ge1\), there is an angle \(\epsilon(K,k,r)>0\), uniform in \(d\), with the following property. Take \(r\) distinct directions in the \(\epsilon\)-arc about \(d\) and prescribe each of them and its antipode as separate illuminations. If a distinct rival shares all columns, each discrepancy chamber has at least \(4r-1\) independent real eigenfunctions at \(k^2\). For \(r\le3\) it has at least \(4r\). In particular three arbitrarily spaced nearby axes supply all twelve real quadratures, even when their angles form an arithmetic progression. The same rank bounds hold on every exterior open set of \(K\) without assuming any rival. The case of two axes has a direct proof at every spacing. [Two antipodal pairs](../Schiffer_Ansh/scratchpad/time-reversal.md)

To see uniformity, take a sequence of shrinking arcs and pass to a convergent sequence of centers. In a common angular coordinate replace the positive-direction incident exponentials by their Newton divided differences at the first \(j+1\) nodes, \(0\le j<r\), ordering nodes by angle. This is an invertible change of complex basis for each finite list. The divided-difference integral formula shows that their traces converge uniformly on the fixed compact wall to the incident angle derivatives of orders \(j\), divided by \(j!\), at the limiting center. Indeed the \(j\)-th divided difference integrates the \(j\)-th derivative at convex combinations of the nodes over the standard \(j\)-simplex with volume \(1/j!\). Apply this also to their conjugates. Real standing incident fields in the prescribed axes are uniquely parametrized by the real and imaginary parts of the \(r\) positive-direction coefficients. If two independent such fields had zero trace along each list, choose two orthonormal coefficient vectors in this divided-difference basis. Their limits along a subsequence are orthonormal vectors giving independent standing jets of zero trace on the same wall. This contradicts the one-dimensional bound. For \(r\le3\) even one null vector contradicts the order-two exclusion. The relation argument above passes this trace rank to the physical total quadratures for either member of a matching pair. The arc size in this argument depends on the fixed obstacle.

## Which rank losses are attained

For three axes the angular radius guaranteeing full rank **must depend on the obstacle**. For any \(0<\delta<\pi/3\), prescribe the directions with angles \(-\delta,0,\delta\) and their opposites. In dimensionless coordinates \(t=kx\cdot d,\ s=kx\cdot e\), put \(c=\cos\delta>1/2\), \(\beta=\sin\delta\). The six-atom real field
\[
            F(t,s)=\cos t+2\cos(ct)\cos(\beta s)
\]
has a closed smooth zero oval. Define \(L(t)=-\cos t/[2\cos(ct)]\). On \(0\le t\le\pi/2\) it belongs to \([-1/2,0]\). Between \(\pi/2\) and \(\pi/(2c)<\pi\) its numerator is positive and strictly increasing and its denominator positive and strictly decreasing. Thus \(L\) reaches 1 at a unique \(T\) in this interval, with \(L'(T)>0\). The graphs \(s=\pm\arccos L(t)/\beta\), \(-T<t<T\), join at both endpoints to form an embedded regular level curve. In the interior \(\partial_s F\ne0\) on the graphs, and at each joint \(\partial_t F\ne0\). The obstacle enclosed by the oval has diameter at least \(4\pi/(3k\sin\delta)\) from its section at \(t=0\). The scattered field of this superposition vanishes, so the twelve real physical quadratures of the six individual waves have a nontrivial relation. This rank-loss example works at arbitrarily small angular spacings as the obstacle diameter grows.

For jets on one fixed axis, the possible one-dimensional loss is attained at some finite order. On a compact collar about the first simple zero circle of \(J_0(k|x|)\), expand the plane wave as a Taylor series in its incident angle about the prescribed \(d\). Its convergence, including two spatial derivatives, is uniform for angles in \([-\pi,\pi]\) by complex Cauchy estimates on any larger angle disk. Integrate its Taylor polynomials in the real angle with normalized measure and take the real part. These finite standing jets converge in \(C^2\) to the real circular average \(J_0(k|x|)\). For sufficiently large finite order one approximant therefore has a smooth strictly convex zero oval, by the nonzero radial derivative on the circle and uniform \(C^2\) closeness. Its interior is an obstacle with a transparent standing jet. Each construction supplies one obstacle with a transparent superposition. Equality of the individual measured columns for two different obstacles is a stronger condition. Identifying arbitrary distinct pairs with a fixed list at one wavenumber remains open.

## Six preset columns identify finite selections of quasiperiodic ovals

Fix any \(0<\delta<\pi/3\) with \(c=\cos\delta\) irrational, and the six directions just used. They identify every finite nonempty union of the filled nodal ovals described below among all admissible rivals, with arbitrary common translation, size of the union and number of selected components. The result holds simultaneously for all but countably many \(a\in(0,2)\) using the same six directions. The family has no longitudinal period and the six-wave configuration may be concentrated in arbitrarily narrow opposite arcs.

Use \(F_a(t,s)=a\cos t+2\cos(ct)\cos(\beta s)\). The vertical lines \(\cos(ct)=0\) have no zeros of \(F_a\), since a common zero with \(\cos t\) would make \(c\) rational. In each resulting vertical strip the zero set is \(\cos(\beta s)=L_a(t)\), \(L_a=-a\cos t/(2\cos(ct))\). The function \(L_1\) is analytic and nonconstant on each strip, so its critical set over all strips is countable. Exclude the positive \(a\)'s for which \(a|L_1|=1\) at a critical point. Then every solution of \(L_a(t)=\pm1\) is simple. The set \(\{|L_a|\le1\}\) in each strip is a finite disjoint union of nondegenerate closed intervals strictly inside that strip, by divergence at the edges and analyticity.

Over one such interval \([l,r]\) the only zero branches in its interior are
\[
          s=\big(2\pi n\pm\arccos L_a(t)\big)/\beta,\qquad n\in\mathbb Z .
\]
At a \(+1\) endpoint the plus and minus branches at the same index join. At a \(-1\) endpoint the plus branch at index \(n\) joins the minus branch at \(n+1\). In each case the joint is regular by simplicity. If the endpoint signs differ, following a component across the interval and back shifts the branch index by one, so the component is unbounded. If they are equal, the two branches that join form a regular oval. Its bounded interior has no other zero, since for every interior \(t\) these two roots are consecutive in \(s\). Thus all the compact zero components are disjoint unnested ovals, with a one-sign Dirichlet eigenfunction \(F_a\) throughout the inside of each. There are such ovals in the central strip for every allowed \(a\), by the preceding \(L(t)\) calculation with \(L_a(0)=-a/2\). Vertical periodicity gives arbitrarily many.

For a true finite selection of translated ovals the translated \(F_a\), a combination of the six plane waves, has zero scattered field. A rival matching the six individual columns is transparent to the same combination, so its wall lies in this regular zero set. Each compact connected smooth boundary curve must occupy a whole zero component by local equality of regular curves and closedness. Thus the rival is another finite selection of the same unnested ovals. The joint exterior of two such selections reaches the outside of every oval. On an oval selected by only one obstacle, the other's native total for one of the plane-wave incidences gives two independent real Dirichlet eigenfunctions in its interior, by continuation and the two independent incident phases at infinity. But \(F_a\) has one sign there, so \(k^2\) is its simple ground-state eigenvalue. Consequently no oval can differ. This adapts the earlier periodic array proof to a generally nonperiodic zero pattern with both bounded and unbounded components. [Periodic six-wave selection argument](six-wave-periodic-ovals.md)
