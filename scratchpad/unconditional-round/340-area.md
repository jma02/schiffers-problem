# Where a fifth-power list would have to put its modes

For a planar native sound-soft solid in a radius-\(R\) disk let \(A=\max(1,kR)\). Use the one-sided \(C^{1,\mathrm{Dini}}\) class with connected exteriors for the native and every rival, with any number of components. Scale to \(k=1\), center the disk at zero, and write the incident plane as \(e^{ix}\), the transverse coordinate as \(y\), and the native total as \(U=e^{ix}+w\). Put \(m=64\lceil(64A)^2\rceil\) and \(b=1024(m+1)\). For an arbitrary matching rival \(K\), let \(P_b(K)\) denote the union of the fluid components outside \(\overline B_b\) where the rival total and this native analytic field disagree. All areas in this note are in the scaled variables.

For every \(0<\tau\le1\),
\[
 |P_b(K)\cap\{|U|>\tau\}|\le C\big(m^{11/5}+m^2\tau^{-1/2}\big).        \tag{1}
\]
The part with \(x>0\) alone costs \(C m^2\tau^{-1/2}\); the entire part with \(x<0\), regardless of pressure, costs \(C m^{11/5}\). All constants are absolute. Thus for fixed positive native pressure threshold the exponent for this part of the *actual alternate area* is \(22/5\) in \(A\). For the complete list a remaining term is the area of the known small-pressure set in the forward strip. In particular many nearly fifth-power witnesses would force whole three-dimensional mode spaces of the rival to have nearly all their mass where the native pressure is at most \(m^{-1+\eta}\), for any fixed \(0<\eta<1\).

Use the disjoint maximal returning lobes of this **one** rival. Their union \(V_K\) contains \(P_b(K)\), is confined to \(|y|\le C_0m\), and lies within \(r=\sqrt{x^2+y^2}\le Bm^2\). Each outside bounding arc returns to \(\partial B_b\) and is part of a true zero wall for the native field. At \(x>b\), every interval of a lobe in a vertical line has its endpoints on that arc at the same stream value. With \(V=e^{-ix}U\), zero integrated longitudinal current gives \(\|V\|_{L^2(I)}\le\|V_x\|_{L^2(I)}\) on every such interval. The circle and the interval endpoints have zero area in the integrations below. These facts, including the topological argument about detached components, are established in the earlier lobe estimates. [Alternate regions](234-alternate-pockets.md) · [Maximal returning lobes and interval flux](238-lobe-list.md) · [Native stream displacement](202-stream-width.md)

## A real-frequency derivative bound

For \(0\le l\le m\), \(r\ge 4(m+1)\), the dephased outgoing Hankel function satisfies
\[
 |H_l^{(1)}(r)|\le Cr^{-1/2},\qquad
 |(e^{-ir} H_l^{(1)}(r))'|\le C r^{-1/2}\big(r^{-1}+(l+1)^2/r^2\big).                 \tag{2}
\]
For a direct uniform proof put \(v=\sqrt r H_l^{(1)}(r)\), \(p=(1-(l^2-1/4)/r^2)^{1/2}\), and let \(s'=p\). Then \(v''+p^2 v=0\) and \(p\) is bounded above and away from zero. Resolve \(v,v'\) as
\[
 v=p^{-1/2}(a_+e^{is}+a_- e^{-is}),\qquad
 v'=ip^{1/2}(a_+e^{is}-a_- e^{-is}).
\]
Differentiating gives \(a'_\pm=(p'/2p)e^{\mp2is}a_\mp\). The ordinary fixed-order outgoing asymptotic at infinity gives \(|a_+(\infty)|=\sqrt{2/\pi}\), \(a_-(\infty)=0\), taking the additive constant of \(s\) so \(s-r\to0\). Since \(\int_r^\infty |p'|/p\le C(l+1)^2/r^2\), Grönwall bounds both amplitudes uniformly and gives \(|a_-|\le C(l+1)^2/r^2\). The same bound on \(|1-p|\) yields \(|v'-iv|\le C(l+1)^2/r^2\), proving (2). [Outgoing asymptotic and derivative](https://dlmf.nist.gov/10.17)

Put \(W=e^{-ir}w\). The native Hankel coefficients have \(\sum |b_n|^2\le Cm\), \(\sum_{|n|\le m}|b_n|\le Cm\). The factorial tail past \(m\), also with one angular or radial derivative, costs \(O(e^{-cm}r^{-1/2})\) on \(b\le r\le 2Bm^2\) by the geometric majorant starting at \(m+1\); fixed polynomial factors are absorbed in the exponential. This covers every radius used below. Equation (2), first with absolute summation and then with angular Parseval, gives
\[
 \begin{split}
 |W_r|&\le Cm r^{-1/2}(r^{-1}+m^2/r^2),\qquad |W_\theta|\le C m^2 r^{-1/2},\\
 \int_0^{2\pi}|w|^2d\theta&\le Cm/r,\qquad
 \int_0^{2\pi}|w_\theta|^2d\theta\le Cm^3/r,\\
 \int_0^{2\pi}|W_r|^2d\theta&\le (Cm/r)(r^{-1}+m^2/r^2)^2 .              \tag{3}
 \end{split}
\]
[Physical coefficient and flux bounds](191-all-size-planar-list.md) · [Differentiated tail majorant](195-distant-walls.md)

## Returning arcs cannot reach far behind the native disk

Put \(X=L m^{6/5}\) for a sufficiently large absolute \(L\). Suppose a returning arc reached \(x=-2X\). A connected subarc must traverse \(-2X\le x\le-X\) between the two vertical sides. Throughout this subarc \(|y|\le C_0m\), \(r\asymp X\), and \(|W|=1\). The zero relation is that \(\phi=r-x+\arg W\) equals \(\pi\) modulo \(2\pi\); use any local phase determination. By (3) and the Cartesian derivative formulas,
\[
 |W_x|\le C(m/X^{3/2}+m^3/X^{5/2}),\qquad
 |W_y|\le C(m/X^{3/2}+m^3/X^{5/2}+m^2/X^{3/2}).
\]
The first bound can be made at most \(1/4\). Because \(x<0\), \(\phi_x=x/r-1+\Im(W_x/W)<-1/2\). Also \(|\phi_y|\le C(1+m^2/X^{3/2})\). Along this smooth wall its tangent therefore has a nonzero \(y\) component. That component keeps its sign along the traversing subarc, so the subarc is a single graph \(x=x(y)\) and
\[
 X\le C m(1+m^2/X^{3/2}) .
\]
This is impossible for sufficiently large \(L\). Every lobe is bounded by its returning arc and the collapsed reporting disk, so it too stays in \(x\ge-2L m^{6/5}\). Bounded values of \(m\) can be covered by increasing \(L\) using the global guard. The stream width now bounds all its backward area, simultaneously for the disjoint maximal lobes, by \(C m^{11/5}\).

## Squared native pressure in the forward part

Fix \(X\ge b\). In the downstream strip \(x>X\), \(|y|\le C_0m\), one has \(0\le 1-x/r\le C m^2/r^2\). In the derivative of \(V\) the unit incident envelope disappears, and
\[
 |V_x|\le |1-x/r|\,|w|+|W_r|+|y|r^{-2}|w_\theta|.
\]
Integrate its square over the strip up to the guard. For each term use its coefficient bound on the strip and then integrate the corresponding nonnegative squared field over the *whole circle*. Equation (3) and the polar Jacobian yield
\[
 \int_{V_K\cap\{x>X\}}|U|^2
 \le \int_{\{x>X,\ |y|\le C_0m,\ r\le Bm^2\}}|V_x|^2
 \le C\int_X^\infty (m/r^2+m^5/r^4)\,dr
 \le C(m/X+m^5/X^3).                                                     \tag{4}
\]
The first inequality sums the zero-flux estimate over the disjoint vertical intervals of all maximal lobes, and then integrates in \(x\). Using a truncated upper radial endpoint gives the same bound if \(X\) reaches the guard. The forward area up to \(x=X\) is at most \(C m X\). Chebyshev beyond \(X\) and the choice \(X=b\tau^{-1/2}\) therefore give \(C m^2\tau^{-1/2}\) for the forward area where \(|U|>\tau\). More explicitly if \(X\le Bm^2\) the first term in (4) is bounded by a fixed multiple of the second. If \(X>Bm^2\) the outer integral is empty. This completes (1).

## The part of the three-mode count left in the forward strip

The following remaining set uses just the native field in known free fluid:
\[
 Z_\tau=\{x>b,\ |y|\le C_0m,\ r\le Bm^2,\ |U(x,y)|\le\tau\}.
\]
The slice \(0<x\le b\) costs \(O(m^2)\). Consequently the full one-wave list satisfies
\[
 \log_2 L\le C(m^{11/5}+m^2\tau^{-1/2})+\frac{|Z_\tau|}{2\pi j_{0,1}^2}.                \tag{5}
\]
Indeed at most \(O(m^2\log(2+m))\) bounded chambers of one rival encounter a truncated outer nonzero component of agreement. All its other bounded chambers lie in \(\overline B_b\cup P_b(K)\) and each costs at least \(2\pi j_{0,1}^2\) in area. Apply (1) and the preceding strip localization to the one field carrying the longest comparison path. [Agreement chamber count](234-alternate-pockets.md) · [One-field witness](../../finite_list_short.tex#L600)

There is a stronger statement about occupation of the remaining set that uses the actual rival's modes. On each chamber of the second kind take the complex span of the first Dirichlet eigenfunction and the two physical quadratures at energy one. For every \(0<\delta<1\), at most
\[
                     C\delta^{-1}(m^{11/5}+m^2\tau^{-1/2})               \tag{6}
\]
such chambers have **any** unit vector in their three-dimensional span with \(L^2\) mass greater than \(\delta\) off \(Z_\tau\) (mass means squared norm). To see this choose an orthonormal eigenbasis for each span. The pointwise sum of their squared absolute values on their disjoint chamber union is bounded by \(e/(4\pi)\): the Dirichlet heat kernel at time one dominates the spectral sum with factors \(e^{-\lambda}\) and is itself dominated by the planar free heat kernel. Integrating off \(Z_\tau\) costs just the exposed area of the chamber union there, bounded by (1), the \(O(m^2)\) disk, and the backward lobe estimate. For one chamber that integral is the trace of the off-set mass form on the three-dimensional span and dominates the mass of every unit vector in it. Summation proves (6).

For example suppose a sequence had \(\log_2 L\ge c m^{5/2}\). With \(\tau=m^{-1+\eta}\) and \(\delta=m^{-\beta}\) for \(0<\beta<\min(3/10,\eta/2)\), all but \(o(m^{5/2})\) of the charged chambers of an appropriate witness would have at least \(1-\delta\) of the mass of **every** unit vector in their respective three-mode spans in \(Z_\tau\). The agreement-chamber allowance is also \(o(m^{5/2})\). Formula (4) quantifies genuine cancellation of the native pressure in this forward region while (6) concerns pressure modes of the other obstacle. The area of \(Z_\tau\) alone can include near cancellation in fluid connected to infinity. No unconditional estimate here for that remaining dark forward region lowers the fifth-power exponent for \(\log_2 L\). [Existing fifth-power bound](238-lobe-list.md) · [Near-cancellation control without a zero wall](227-forward-cancellation.md)

## The full list in terms of the measured cross section

Put \(S=\sum_{n\in\mathbb Z}|b_n|^2\). With the far-field convention \(w=r^{-1/2}e^{ir}(F(\theta)+o(1))\) at unit wavenumber, \(4S=\int_0^{2\pi}|F(\theta)|^2d\theta\), by the Hankel leading term and Parseval. Every attainable column satisfies
\[
 \boxed{\displaystyle\log_2 L\le C\big[m^2+\min\{mS^2,\ m^2\sqrt S\}\big].}                   \tag{7}
\]
In particular a measured cross section \(S=O(A)\) gives \(\log_2 L=O(A^4)\) without measuring an additional wave or assuming anything about the sizes of the rival solids. A family with \(\log_2L\ge cA^5\) would require \(S\ge c' A^2\) for all large \(A\). The established size-only estimate is \(S\le Cm\), so (7) recovers the fifth power when the cross section takes its largest allowed order.

For the first term in the minimum take \(Q=b\). On \(r\ge Q-1\), the absolute sum of the orders through \(m\) is at most \(C\sqrt{mS/r}\), and the tail costs \(C e^{-cm}/\sqrt r\) up to the existing full radial guard. Thus every native zero and the whole hidden set are inside the enlarged data-dependent guard \(G=C(m+mS)\), increasing \(C\) so that \(|w|<1\) beyond it. One may intersect it with the existing guard. If \(G\le Q\) use the inner disk alone. Otherwise the two-direction native current estimate gives
\[
 |H_F|\le 4Q^2+(12+4\sqrt2)\int_{Q-1<r<G+1}|w|^2\,dx\,dy.
\]
The circular squared mass is at most \(C(S+e^{-cm})/r\) by angular orthogonality, (2), and the differentiated-tail bound, including the harmless unit enlargement at the guard. Consequently \(|H_F|\le C(m^2+mS^2)\), since \(S\le Cm\). The full list obeys the same bound up to its absolute chamber cost. [Two-direction current-area estimate, equation (2)](194-current-area.md)

For the second estimate restrict again to the maximal returning lobes of a single rival. For \(R_1\ge m^{3/2}\) and large \(m\), their portion with \(x<R_1\) is contained in \(r\le C R_1\), by the transverse width and the backward excursion bound. The portion with \(|x|\le b\) costs at most \(C m^2\). On each remaining vertical interval the two endpoints are on the same returning wall even for \(x<-b\); the reporting disk is absent from these lines. The decomposition \(1=V-e^{-ix}w\) and zero flux imply \(\|1\|_{L^2(I)}\le\|V_x\|_{L^2(I)}+\|w\|_{L^2(I)}\). Here \(|V_x|\le |w|+|w_x|\). Integrate over the intervals, then bound the result by the energy of \(w\) in the *whole* annulus \(b<r\le \min(CR_1,Bm^2)\). Equation (2), the angular coefficients and Parseval give \(\int (|w|^2+|\nabla w|^2)\le C(S+e^{-cm})R_1\). Thus the inner lobe cost is \(C[m^2+(S+e^{-cm})R_1]\).

At \(x\ge R_1\) the total length estimate on the vertical line in 238 is \(C(\log(2+m)+m^2/x)^2\). Integrating from \(R_1\) up to \(Bm^2\) costs at most \(C[m^2\log^2(2+m)+m^4/R_1]\), with zero cost if the interval is empty. Take \(R_1=\max(m^{3/2},m^2/\sqrt{1+S})\). Since \(S\le Cm\), this bounds the total alternate area by \(C m^2[\log^2(2+m)+\sqrt{1+S}]\). The agreement-chamber allowance \(O(m^2\log(2+m))\) and inner disk can be absorbed. [Far transverse length packing](238-lobe-list.md#length-packing-and-the-full-cardinality) · [Alternate chamber count](234-alternate-pockets.md)

For \(S\ge\log^4(2+m)\) the logarithmic term is absorbed by \(\sqrt S\). For smaller \(S\), the bound \(C(m^2+mS^2)\) is already \(O(m^2)\), since \(\log^8(2+m)\le C m\). This proves both alternatives in (7). The improvement is quantitative for measured columns below the largest cross-section scale. Excluding that scale for actual matching pairs, or controlling the small-pressure regions described in (5) independently of the column, would be needed for a smaller universal size-only exponent from these arguments.

## A smaller exponent for every fixed smooth native shape

Fix any nonempty bounded **smooth** planar sound-soft solid \(D\) with connected exterior. Take any fixed enclosing radius \(R>0\). At all positive frequencies and all real incident directions, its full list against the entire one-sided \(C^{1,\mathrm{Dini}}\) class satisfies
\[
              \log_2 |\mathcal F(F_D(k,d))|\le C_D(1+kR)^{5/2}.                     \tag{8}
\]
Translation, rotation and simultaneous rescaling of this fixed template have the same conclusion in dimensionless units. The high-frequency estimate is uniform in \(d\); its constant and the threshold for the free exterior annulus may depend on the shape of \(D\). In particular (8) applies even to a fixed trapping shape. It gives no shape-independent \(5/2\) exponent over the full class.

To prove it, temporarily work in fixed physical coordinates, with \(P_D=-\Delta^D_{E_D}\). For this fixed smooth Euclidean exterior take a sufficiently distant fixed annulus. For compactly supported cutoffs there, the real-axis outgoing resolvent, cut off on both sides, has \(L^2\)-operator norm \(O_D(k^{-1})\) for all sufficiently large \(k\). This holds even with trapping inside. The cited result uses a weighted cutoff equal to one far enough out before applying the decaying weight. On any chosen fixed compact subannuli farther out, that weight is bounded below. Complex conjugation interchanges the two resolvent signs at a real frequency. [Cardoso and Vodev, Corollary 1.3, (1.12)](https://www.esi.ac.at/preprints/esi1044.pdf#page=5) · [Use for actual plane totals outside the black box](../two-exterior-poles-at-a-buried-one-wave-match.md#a-measured-backscatter-condition-when-the-smaller-exterior-has-only-one-pole)

Choose a smooth cutoff \(\eta\) zero near \(D\), equal to one past one such annulus. Then \(U_D-\eta e^{ik d\cdot x}\) is outgoing, with zero Dirichlet trace and commutator source supported in that annulus of \(L^2\) norm \(O_D(k)\), uniformly in \(d\). The resolvent estimate gives \(\|w\|_{L^2}=O_D(1)\) on a predetermined somewhat farther fixed annulus (where \(\eta=1\)); the interior energy estimate on a smaller annulus gives \(\|\nabla w\|_{L^2}=O_D(k)\). Take a second smooth cutoff changing from zero to one there, zero on its inner side. Its product with \(w\), now defined on the whole plane, is the outgoing free resolvent of a source \(f\) on a fixed annulus of \(L^1\) norm \(O_D(k)\). In the standard planar outgoing normalization, the Hankel coefficient \(b_n\) of this field is a fixed constant times an angular moment of \(J_{|n|}(k|z|) f(z)\), by the free Green expansion. Equivalently, expand the free far-field integral in the receiver angle. The real-argument Poisson bound for \(J_l\) gives, with fixed constants depending only on this annulus and \(D\),
\[
                 |b_n|\le C_D k\,(c_D k)^{|n|}/|n|! .                              \tag{9}
\]
These are also the coefficients of the physical scattered field in the scaled variables, where its radial factors are \(H^{(1)}_{|n|}(r)\). [Bessel integral representation](https://dlmf.nist.gov/10.9)

Choose an integer \(M\asymp_D 1+kR\) sufficiently large relative to \(kR\) and \(c_D k\). At order \(M+1\) the majorant (9) is at most \(e^{-cM}\); beyond there its successive ratios are at most a chosen small absolute constant, even after multiplication by \(e^{2\pi}\). The unit-plane flux identity gives \(S\le\sqrt{2M+1}\sqrt S+O(e^{-cM})\) by Cauchy–Schwarz through \(M\), so \(S\le C M\). There is no polynomial prefactor in this last inequality. We now have the hypotheses to use the radial, angular and lobe estimates with **\(M\)** as cutoff. For clarity the needed ingredients are as follows.

* The real Hankel bound at orders through \(M+1\) and the order recurrence beyond it control the tails in field and derivatives on \(r\ge 4(M+1)\). The successive factorial-times-Hankel majorant ratios are bounded by \(c_D k/(M+1)+2c_D k/r\), as small as required after the choice of \(M\). The full guard is \(O(M^2)\) and the stream displacement outside \(4(M+1)\) is \(O(M)\) by the circular energy and the oscillatory interference estimate of 202. The scaled solid lies well inside this circle. [Stream proof and its coefficient hypotheses](202-stream-width.md#uniform-displacement-of-the-stream-from-the-incident-height)
* At reporting radius \(b_M=1024(M+1)\), the number of bounded truncated native nonzero components is \(O(M^2\log(2+M))\). In the radial Jensen proof the normalized Hankel products have logarithmic bound \(C\log(2+M)+CM^2/|z|\) on \(\Re z\ge 512(M+1)\), from (9), the same recurrence and the low-order Volterra bound. The far real anchor lies at \(O(M^2)\). On the dyadic circles the angular majorant tolerates the factor \(e^{2\pi |n|}\) by the choice above, and counting chambers entirely within the first circle costs \(O(M^2)\) by area. These give exactly the weighted ray, angular projection and circle-arc bounds used for the truncated components. [Radial and circular counts](193-ray-count.md) · [Truncation at the reporting circle](234-alternate-pockets.md)
* The actual returning lobes of one candidate have width \(O(M)\) by the stream bound. On \(x\ge M^{3/2}\) the two-variable envelope has logarithmic majorant \(H=C(\log(2+M)+M^2/x)\) on the complex windows of 238: the low-order normalized Hankel estimate costs \(CM^2/x\); the new factorial majorants contract by (9), the order recurrence, and the extra angular multiplier \(e^{O(M/x)}\) per order. The real anchor follows from the stream displacement just stated. The flux, analytic differential inversion, polynomial interval estimate and zero packing then give total transverse length \(O(H^2)\) on each such slice. Behind \(x=M^{3/2}\) the backward extent estimate above, or the weaker one in 238, leaves area \(O(M^{5/2})\). Integrating \(H^2\) to the guard costs \(O(M^{5/2})\) as well. All these downstream arguments use the kernel equation at scaled frequency one and the stated coefficient bounds. [Interval packing in a single actual rival](238-lobe-list.md)

The longest tree path is carried by one matching candidate, charged to the truncated native components, \(B_{b_M}\), and its alternate regions. These three terms are \(O(M^{5/2})\) altogether. Bounded physical frequencies fall under the original size-only theorem after enlarging \(C_D\). This proves (8).
