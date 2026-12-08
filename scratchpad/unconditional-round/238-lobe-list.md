# A fifth-power bound for the full planar list

For a planar sound-soft native obstacle of enclosing radius \(R_{\rm nat}\), put \(A=\max(1,kR_{\rm nat})\). The full list for one prescribed traveling plane satisfies
\[
                             \log_2 L\le C A^5.                 \tag{1}
\]
Only the native has a size bound. All candidates have one-sided \(C^{1,\mathrm{Dini}}\) walls and connected exterior, with arbitrary numbers of material components. This count uses the area where an individual rival can have a different exterior continuation. The separate full-hidden-area proof gives \(k^2 |H_F|=O(A^{6-1/32})\). [Alternate-pocket count and measured lobes](234-alternate-pockets.md) · [Transverse flux and polynomial inversion](238-transverse-flux.md)

Use the preceding note's coordinates and normalization \(k=1\), \(p=e^{ix}\), \(V=e^{-ix}U\), \(m=64\lceil(64A)^2\rceil\). Set the reporting-circle radius \(b=1024(m+1)\). Its native circle trace is nontrivial and has \(O(b)\) zeros. The number \(c_D(b)\) of bounded truncated native nonzero chambers outside it is \(O(m^2\log m)\). For a given matching obstacle \(K\) let \(P_b(K)\) be the union of its outer fluid components on which the two physical fields differ. The [alternate-pocket inequality](234-alternate-pockets.md) gives
\[
     \log_2 L\le c_D(b)+\bigl(|B_b|+\max_K |P_b(K)|\bigr)/(2\pi j_{0,1}^2).
                                                                    \tag{2}
\]
In particular it suffices to control **one actual candidate's** outside pockets at a time.

## The actual returning lobes of one rival stay in a width of order \(m\)

For this fixed candidate take precisely the exposed returning arcs in the proof of (7) of the alternate-pocket note. Each is a simple native zero wall outside \(B_b\) from the circle to itself, allowing equal endpoints, with the unbounded outer fluid on its exposed side. After collapsing \(\overline B_b\) to a point their images are Jordan loops meeting only at that point. Their bounded sides are disjoint or nested. Keep only the maximal ones and denote their union outside \(\overline B_b\) by \(V_K\). They have disjoint interiors, the collection is finite, and \(P_b(K)\subset V_K\). Detached closed walls enclose only material in the separation argument. If the whole disk is contained in a candidate component, the outer fluid is connected and \(P_b(K)\) is empty.

The global native stream function \(\Psi\), defined by \(\nabla\Psi=(-J_y,J_x)\), is constant along each of these native zero arcs. For \(r\ge4(m+1)\) the [uniform stream displacement estimate](202-stream-width.md) gives \(|\Psi-y-c_\infty|\le C m\). Every arc meets \(r=b=O(m)\) and stays in \(r\ge b\). Hence its entire transverse range and every bounded lobe lie in \(|y|\le Y_0=C_0m\) for an absolute \(C_0\). Every zero of the native field also has \(r\le Bm^2\) by the uniform outgoing guard. These enclosures hold for the union of the maximal lobes. We may fix a larger absolute constant in \(Y_0\) for use below.

Put \(R=m^{3/2}\). For large \(m\) no returning arc can reach \(x\le-R\). To see this, an arc starting on the reporting circle and doing so must have a connected portion in \(-R\le x\le-R/2\) that joins the two vertical sides. On this portion \(r\asymp R\) and \(|y|\le Y_0\). Write \(W=e^{-ir}w\) for the scattered field with its radial phase removed. The [differentiated real Hankel estimates](192-logarithmic-area.md) give
\[
 |W_r|\le C m^{-2}(1+(r/m^2)^{-7/2})=O(m^{-1/4}),\qquad
 |W_\theta|\le C m(r/m^2)^{-1/2}=O(m^{5/4}).
\]
These come directly from the displayed Hankel errors and the coefficient tail for \(r\ge2(m+1)\) throughout the stated backward slab. In Cartesian coordinates \(|\partial_x\theta|=|y|/r^2\) and \(|\partial_y\theta|=|x|/r^2\). It follows that \(|W_x|+|W_y|=o(1)\) on this portion. At a zero \(|W|=1\) and the phase \(\phi=r-x+\arg W\) is constant modulo \(2\pi\) along the arc. Its local lifts have \(\phi_x=-2+o(1)\), \(\phi_y=o(1)\). Thus the smooth arc is locally a graph \(x=x(y)\) with \(|dx/dy|<1\), and its transverse coordinate is monotone along the connected crossing portion. The net change in \(x\) is at most \(2Y_0<R/2\), a contradiction. The bounded lobe has the same lower bound on its abscissa since its boundary consists of that arc and circle points. This is where the requirement of a genuine return to the reporting circle is used.

At \(x\ge R>b\), a transverse interval \(I\) of any one maximal lobe has both endpoints on its one native zero arc. The two endpoints have the same \(\Psi\), so (2) of the transverse-flux note gives \(\|V\|_{L^2(I)}\le\|V_x\|_{L^2(I)}\). Intervals of **all** the chosen lobes have disjoint interiors on this slice, whatever the field values used by the rival behind them.

## Complex growth and its distribution on a single slice

Take \(R\le x\le Bm^2\) and put \(H=C_1(\log m+m^2/x)\) for a sufficiently large absolute \(C_1\). The complex estimate (3) of the transverse-flux proof with \(Y_0=C_0m\) gives
\[
       |V(z,u)|\le e^H\quad(|z-x|\le x/4,\ |u|\le100Y_0).
\]
The outgoing complex estimate follows because every exponent \(m^2/x,mY_0/x,Y_0^2/x\) is \(O(m^2/x)\), and the omitted fixed constants can be absorbed in \(C_1\). For the transverse anchor, use the native stream directly. Along \([2Y_0,3Y_0]\) at the chosen abscissa its two endpoint values differ by at least \(Y_0/2\) upon enlarging \(C_0\) in the displacement estimate. There \(|U_x|\le Cm\) by the real Hankel estimates through \(m+1\), their derivative recurrence and the factorial tail. Since \(\partial_y\Psi=\Im(\bar U U_x)\), some \(y_*\) has \(|U(x,y_*)|\ge c/m\). Write \(f(y)=V(x,y)\). The normalization by \(f(y_*)\) costs \(O(\log m)\), absorbed in \(H\). Jensen on a disk centered there counts at most \(CH\) real zeros of \(f\) in \([-Y_0,Y_0]\). The normalized field has the sublevel measure bound \(C Y_0\exp[-c\log(1/\epsilon)/H]\) there, by the [one-variable sublevel lemma](226-modulus-area.md).

Here is a local consequence of the same complex bound. For disjoint room or lobe intervals \(I\subset[-Y_0,Y_0]\) of lengths \(1\le\ell\le2Y_0\), write \(a_I\) for the midpoint. There is a single multiset of at most \(C H\) complex numbers \(z_j\), independent of the interval, for which
\[
 \sup_{|u-a_I|\le4\ell}|f(u)|
       \le \exp(C\lambda_I)\,\|f\|_{L^2(I)}/\sqrt\ell,\qquad
 \lambda_I=1+H\ell/Y_0+
              \sum_j\min\{1,\ell/|z_j-a_I|\}.                      \tag{3}
\]
Interpret a zero denominator as contributing 1. To prove this, use a disk about \(y_*\) of radius between \(30Y_0\) and \(32Y_0\) avoiding boundary zeros. The larger analytic disk, nonzero anchor and Jensen bound the number of its zeros \(z_j\) by \(CH\). Divide the normalized field by the corresponding disk Blaschke product. Its zero-free quotient has modulus \(\le e^{CH}\) in the disk and modulus at least one at the anchor. Interior Harnack and harmonic derivative estimates applied to a constant minus its log modulus bound the gradient of the log modulus by \(CH/Y_0\) on \(|u-y_*|\le16Y_0\). The denominators of the individual Blaschke factors have log-modulus gradients at most \(C/Y_0\) there. All disks \(|u-a_I|\le4\ell\) under consideration lie in this inner region. The factors from the quotient and these denominators therefore have a combined log-modulus oscillation \(O(H\ell/Y_0)\). For numerator roots with \(|z_j-a_I|>8\ell\) the individual oscillation is \(O(\ell/|z_j-a_I|)\). For the \(p\) remaining roots the monic product has supremum at most \((12\ell)^p\) on the disk and modulus at least \((c\ell)^p\) on at least half of \(I\). The latter follows by applying the real-polynomial mass-quantile argument of the [sublevel lemma](226-modulus-area.md) to any subset of length \(\ell/2\) where this monic polynomial is small; it also follows directly from Lagrange interpolation at its \(p+1\) mass quantiles. This proves (3), since the near-root sum in \(\lambda_I\) is at least \(p/8\). The quotient and normalized-field constants cancel from the ratio.

## Flux forces short intervals

For any complex polynomial \(P\) of degree at most \(n\), the interval \(L^2\) Markov inequality gives
\[
        \|P^{(h)}\|_2\le (C n^2/\ell)^h\|P\|_2 .
\]
For a direct proof on \([-1,1]\), expand in the orthonormal Legendre polynomials. The usual \(P_j\) with \(P_j(1)=1\) have \(\|P_j\|_2^2=2/(2j+1)\) and \(\|P'_j\|_2^2=j(j+1)\). The latter follows by expanding \(P'_j\) in lower Legendre polynomials: their inner products are the boundary terms \(1-(-1)^{j+l}\) by integration by parts and orthogonality. The sum of squared derivative norms of the normalized basis through \(n\) is \(O(n^4)\). Cauchy–Schwarz, rescaling and iteration prove the displayed inequality, also for complex coefficients.

Each interval with zero current then satisfies
\[
                            \ell\le C(H+\lambda_I^2).               \tag{4}
\]
For details, if \(\ell\ge1\) the global sublevel estimate gives
\[
  \|f\|_{L^2(I)}/\sqrt\ell\ge e^{-C H(1+\log(2Y_0/\ell))}.
\]
Indeed the normalized sublevel inequality at level \(e^{-C H(1+\log(2Y_0/\ell))}\) bounds the exceptional length by \(\ell/2\) for a large constant, and \(|f(y_*)|\ge c/m\) is absorbed by enlarging it. To control the longitudinal derivative apply (5) of the [transverse-flux proof](238-transverse-flux.md): the inverse power series of \(s=t(2i+t)\) at zero has coefficients \(|c_j|\le C_7^j\), and the exact gauged Helmholtz equation is \(\partial_x(2i+\partial_x)V=-\partial_y^2 V\). Thus for \(J_0=\lceil C_2 H\rceil\),
\[
 V_x=\sum_{j=1}^{J_0-1}c_j(-\partial_y^2)^j V+E,\qquad
 |E|\le e^H C_3^{J_0}(8J_0/x)^{J_0}.
\]
The residual is a polynomial in \(\partial_x\) of orders \(J_0\) through \(2J_0\), estimated by Cauchy in the longitudinal disk. Because \(H=O(m^{1/2}+\log m)\), \(x\ge m^{3/2}\), and \(\log(x/(8J_0))\ge c\log m\), its bound is at most \(\|f\|_2/(100\sqrt\ell)\) upon choosing \(C_2\) sufficiently large.

Suppose \(\ell\ge C_5(H+\lambda_I^2)\) for a large constant to be chosen. Split the expansion of \(V_x\) into derivative orders \(h=2j\) below and above \(h_0=\lceil C_6\lambda_I\rceil\). For \(h_0\le h\le 2J_0\), Cauchy on radius \(\ell\) at each interval point and (3) give
\[
           \|f^{(h)}\|_2\le e^{C\lambda_I}(h/\ell)^h\|f\|_2.
\]
As \(\ell\) exceeds an arbitrarily large multiple of \(J_0\), and \(|c_j|\le C_7^j\), these orders together contribute at most \(\|f\|_2/16\) by taking fixed \(C_6,C_5\) large enough. For lower orders take a Taylor polynomial centered at \(a_I\), of degree \(n_I=\lceil C_8\lambda_I\rceil\) with \(C_8\) much larger than \(C_6\). On the disk of radius \(2\ell\) its error is at most \(2e^{C\lambda_I}2^{-n_I}\|f\|_2/\sqrt\ell\) by (3). The derivatives on \(I\) up to \(\min(h_0,2J_0)\) cost an extra \(h!/\ell^h\le1\); even after summing their coefficients, the total contribution from the errors is at most \(\|f\|_2/16\). Finally, using \(\ell\ge C_5\lambda_I^2\), the \(L^2\) polynomial Markov inequality bounds the sum of the remaining polynomial terms by \(\|f\|_2/4\) if \(C_5\) is large relative to \(C_8^2\). Together with the longitudinal residual these estimates contradict \(\|f\|_2\le\|V_x\|_2\); the norm is positive by the analytic anchor. This proves (4).

## Length packing and the full cardinality

To sum (4) without a logarithm, first note that there are \(O(H)\) intervals altogether, using their distinct left endpoints. Those with \(\ell\le C_9H\) cost total length \(O(H^2)\). For longer intervals group \(L\le\ell<2L\) with dyadic \(L\). Write \(p=3/2\). In each such group
\[
                            \sum_I \lambda_I^{p}\le C H^{p}.        \tag{5}
\]
In fact the centers on the real axis are spaced by at least \(L\). For each fixed complex zero \(z_j\) the contributions \(\min(1,\ell/|z_j-a_I|)\) have \(\ell^p\) norm at most an absolute constant, by ordering the centers by distance to \(\Re z_j\) and summing \(C\sum_{n\ge1}n^{-p}\). The unit term has norm \(O(H^{1/p})\), and the \(H\ell/Y_0\) term has norm \(O(H)\) by disjointness. Sum in \(\ell^p\) over at most \(CH\) zeros to obtain (5). Taking \(C_9\) sufficiently large in (4) gives \(\lambda_I\ge c\sqrt L\) on these groups. Their total length at a given scale is therefore at most \(C H^{3/2}L^{1/4}\). Since \(\lambda_I\le C H\), (4) bounds all lengths by \(C H^2\). Summing the increasing geometric powers up to this largest scale gives \(O(H^2)\) total length for the whole slice.

The exterior integral is
\[
     |V_K\cap\{x\ge R\}|\le C\int_R^{Bm^2}(\log m+m^2/x)^2\,dx
                    \le C(m^2\log^2m+m^4/R)=O(m^{5/2}).
\]
The part with \(x<R\) lies in \([-R,R]\times[-Y_0,Y_0]\), by the backward-wall and stream estimates. Its area is therefore \(O(mR)=O(m^{5/2})\). Thus \(|P_b(K)|\le |V_K|=O(m^{5/2})\) uniformly in the single candidate \(K\). Insert this in (2) and use \(m=O(A^2)\) to obtain (1). Summing over hypothesized arcs from different candidates would count overlapping lobes; the full-list comparison tree needs only one actual candidate to carry its path chambers.

## What the two endpoint zeros imply

The quadratic power of the degree in the interval derivative bound stays sharp for a polynomial positive throughout the open interval with simple zeros at both ends. With \(T_n(\cos\theta)=\cos(n\theta)\), put \(K_n=(1-T_n(x))/(1-x)\) and \(P_n=(1-x^2)(1+K_n)^2\) on \([-1,1]\), with the polynomial value at \(1\). It has degree \(2n\). For \(t=1-x\), the trigonometric formula gives \(0\le K_n\le\min(n^2,2/t)\). Hence \(|P_n|\le C\min(n^4t,1/t)\) and integration gives \(\|P_n\|_2\le Cn\). At \(x=\cos(\pi/n)\) for \(n\ge2\), \(P_n\ge cn^2\) at distance \(O(n^{-2})\) from its zero at \(1\). Cauchy–Schwarz gives \(\|P_n'\|_2\ge cn^3\). Multiplication by \(1+ix\) preserves the lower bound on the derivative norm and makes the real and imaginary parts linearly independent. An improvement based on neighboring slices could still use the Helmholtz equation and the fact that their endpoints lie on the same wall.
