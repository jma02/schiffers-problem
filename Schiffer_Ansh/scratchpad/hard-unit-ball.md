# One plane wave determines a sound-hard ball when \(0<ka\le1\)

Let the true obstacle be a ball of radius \(a\) in three dimensions. For any fixed \(k>0\) with \(ka\le1\), and any one prescribed incident direction, its complex far field distinguishes it from every admissible sound-hard competitor, including disconnected and nonconvex competitors of arbitrary size. The proof uses the symmetry argument in the **zonal-data** experiment and the punctured-space continuation and meridional contact argument in **hard-small-ball**. The two estimates below replace the earlier \(ka\le10^{-3}\) inclusion and interior sign estimates. They cover the endpoint \(ka=1\).

## 1. An exterior phase excludes protrusions

Put the center at zero and remove its constant incident phase. Write \(x=ka,\ y=k|p|,\ I=e^{ikp\cdot d},\ u=I+w\). Denote the spherical Bessel and Hankel functions by \(j_l,n_l,h_l=j_l+i n_l\). On the physical exterior \(y\ge x\), the plane-wave expansion, \(|P_l|\le1\), and monotonicity of \(|h_l(y)|\) give
\[
 |w(p)|\le\sum_{l=0}^\infty W_l(x),\qquad
 W_l=(2l+1)|j_l'(x)|\,|h_l(x)/h_l'(x)|.
\]
For monotonicity, \(y^2|h_l(y)|^2\) is a polynomial in \(y^{-2}\) with nonnegative coefficients, as proved from the radial recurrence in **one_sided_small**.

Here are explicit majorants on \(0<x\le1\).

* Since \(j_0'=-j_1\), \(|j_0'|\le x/3\), and \(|h_0/h_0'|=x/\sqrt{1+x^2}\), \(W_0\le 1/(3\sqrt{2})\).
* The exact ratio \(|h_1/h_1'|=x\sqrt{1+x^2}/\sqrt{4+x^4}\) and the differentiated Taylor series for \(j_1\) give
\[
W_1\le x(1-3x^2/10+x^4/56)\sqrt{(1+x^2)/(4+x^4)}
\le(1-3/10+1/56)\sqrt{2/5}.
\]
Both displayed factors depending on \(x\) increase: the derivative of the polynomial factor is at least \(1-9/10\), and the sign governing the second factor in \(X=x^2\) is \(4-2X-X^2>0\).
* The recurrence \(h_{l+1}/h_l=(2l+1)/x-h_{l-1}/h_l\) and \(|h_0/h_1|=x/\sqrt{1+x^2}\le x\) imply \(|h_{l-1}/h_l|\le x\) for all \(l\ge1\). In particular \(|h_1/h_2|\le x/(3-x^2)\). By \(h_l'=h_{l-1}-(l+1)h_l/x\) and the differentiated \(j_2\) series,
\[
W_2\le
\frac{2x^2(1-x^2/7+x^4/168)}
{3(3-x^2/(3-x^2))}
\le \frac{4}{15}(1-1/7+1/168).
\]
The numerator after its constant factor increases, and the positive denominator decreases. The differentiated power series for \(j_l\), \(l\ge1\), is alternating with decreasing terms on this interval. The ratios of successive absolute terms after index \(m\ge0\) equal \(x^2(l+2m+2)/[2(m+1)(2l+2m+3)(l+2m)]\). This justifies truncating the first three terms for \(l=1,2\), and at the first term below.
* For \(l\ge3\), \(W_l\le l x^l/[(l+1-x^2)(2l-1)!!]\le1/(2l-1)!!\). The tail sum is at most \((1/15)/(1-1/7)=7/90\).

Thus \(\sum_l W_l <0.23571+0.45402+0.23016+0.07778<0.998\). In particular
\[
\phi=k p\cdot d+\operatorname{Arg}(1+w/I)
\]
is a single-valued real phase on the entire closed physical exterior, using the principal argument on the right half-plane. Its smoothness up to the wall follows from the nonzero lower bound for \(|u|\).

Let \(E\) be the exterior of the ball, \(G\) the unbounded joint exterior with any equal-data rival, and \(J=\operatorname{Im}(\bar u\nabla u)\). We have \(\operatorname{div}J=0\) and
\(\operatorname{div}(\phi J)=|u|^2|\nabla\phi|^2\). The Neumann condition makes \(\phi J\) tangent to the boundary of the ball and, from within \(G\), to the rival boundary. Take one smooth compact cutoff equal to one on a ball containing both obstacles, going to zero beyond it. Apply the divergence identity with this cutoff on \(E\) and on \(G\). For the identity on \(G\), also cut off at distance \(\epsilon\) from the union of both closed obstacles, as in **hard-small-ball**, Experiment 1. On each active layer the gradient of the distance is the nearest individual surface normal. The field in \(G\) agrees with that obstacle's physical field and has a continuous gradient up to its own boundary. Its normal component therefore tends uniformly to zero on the active layer. The factors \(u,\phi\) are bounded on the support, the layer volume is \(O(\epsilon)\), and the cutoff gradient is \(O(1/\epsilon)\). Thus the cutoff error tends to zero. On subtracting the two identities the outer terms cancel, leaving
\[
\int_{E\setminus G}|u|^2|\nabla\phi|^2=0.
\]
Here outside the support's inner ball \(E=G\). A protruding rival would give an open ball in \(E\setminus G\), on which \(u\) has constant phase. A nontrivial real linear combination of its real and imaginary parts would vanish there. Unique continuation then contradicts the traveling wave asymptotics on the incident ray. Consequently the rival is contained in the true ball.

**What worked.** A global phase lift permits a centered comparison even for a rival of unknown extent. Separating the first three modes keeps the absolute-value bound strictly below the incident amplitude at the endpoint.

**Where the estimate stops.** The absolute-mode majorant eventually exceeds one. This estimate alone does not establish an exterior phase or exclude protrusions at arbitrary frequency.

## 2. Equatorial sign test throughout the interior

Use \(q_l=j_l'(x)/n_l'(x)\) and \(A_l(y)=j_l(y)-q_l n_l(y)\) as in **hard-small-ball**. Its expansion is
\[
 u=\sum_{l\ge0}(2l+1)i^lP_l(p\cdot d/|p|)\,\frac{A_l(y)}{1-iq_l}.
\]
All signs from the previous equatorial calculation persist on \(0<y\le x\le1\). For clarity, \(j_l(t)>0\) for all degrees and \(j_l'(t)>0\) for \(l\ge1\) follow from the alternating series, and \(j_0'=-j_1<0\). Set \(m_l=-n_l\). Since \(m_0=\cos(t)/t>0\) and \(m_1/m_0=1/t+\tan t\), the recurrence yields \(m_l/m_{l-1}\ge1/t\) for every \(l\ge1\). It follows that \(n_l'>0\), using \(n_l'=(l+1)m_l/t-m_{l-1}\) for \(l\ge1\) and the explicit zeroth derivative. Thus \(q_0<0,\ q_l>0\) for \(l\ge1\), and \(A_l(y)>0\) for \(l\ge1\).

At a variable argument \(t\) the ratio \(Q_l=j_l'/n_l'\) satisfies \(Q_l'=(l(l+1)-t^2)/(t^4 n_l'^2)\) by the differential equation and Wronskian. Consequently for \(y<x\) one has \(A_0'(y)>0\) and \(A_l'(y)<0\) for all higher degrees. The only competing signs in the real radial derivative occur between the monopole and the other even degrees. Write
\[
D_0(t)=t^2 n_0'(t)=\cos t+t\sin t,\qquad
D_2(t)=t^4 n_2'(t)=(9-4t^2)\cos t+(9t-t^3)\sin t .
\]
The derivatives are \(D_0'=t\cos t\ge0\) and \(D_2'=(t-t^3)\cos t+t^2\sin t\), with \(0\le D_2'\le t\). Therefore \(D_0(t)\ge1\) and \(9\le D_2(t)\le9+1/2\). The sign of the integral for each \(Q_l\) gives
\[
A_0'(y)=\frac{D_0(y)}{y^2}\int_y^x\frac{t^2}{D_0(t)^2}\,dt
\le \frac{x^3-y^3}{3y^2},
\qquad
|A_2'(y)|\ge\frac{9(6-1)}{(9+1/2)^2}\frac{x^5-y^5}{5y^4}.
\]
The upper bound on \(j_2'\) gives \(0<q_2\le2/135\). Using \((x^5-y^5)/5\ge y^2(x^3-y^3)/3\), the ratio of the quadrupole contribution to the monopole contribution in the real equatorial radial derivative is bounded below by
\[
\frac{(5/2)|A_2'(y)|/(1+q_2^2)}{A_0'(y)/(1+q_0^2)}
\ \ge\ \frac{(5/2)45}{(9+1/2)^2(1+(2/135)^2)}>1.24.
\]
This includes radii arbitrarily close to the physical wall.

On the punctured open equatorial disk the even angular weights \(i^lP_l(0)\) are positive. Thus \(\Re u_\rho<0,\ \Im u_\rho<0\), where \(\rho\) is cylindrical radius. The odd axial weights \(i^lP_l'(0)\) are positive imaginary, so \(\Re u_z<0<\Im u_z\). Hence the meridional determinant is strictly negative. Every rival has a meridional normal away from the axis by the zonal-data symmetry theorem. Its boundary cannot meet the open punctured equator. The field's real part tends to \(+\infty\) towards the center along the equator: the quadrupole diverges positively as a multiple of \(y^{-3}\), every higher even mode is positive, and the monopole is \(O(y^{-1})\). Punctured-space continuation identifies this field with the rival field everywhere in its exterior off the center. Boundedness of the physical rival field up to its wall forces the punctured equator inside the rival. Inclusion from Experiment 1 now places the entire equatorial circle on the rival wall.

Finally apply the meridional tangent-contact proof in **hard-small-ball**, Experiment 3. This argument takes place at positive cylindrical radius for an analytic continued field satisfying \(\operatorname{div}(\rho\nabla u)+k^2\rho u=0\). It applies at every positive frequency. The equatorial contact propagates to the whole sphere, and connectedness of the rival exterior forces equality of obstacles.

**What worked.** The monotonicity of the normalized zeroth Neumann derivative avoids losing the monopole bound near \(ka=1\). A strict equatorial sign detects the interior side of the wall and works even for a rival that initially could have touched the singular center.

**Where this step stops.** The positivity of all radial coefficients and the bound for the normalized second derivative used \(t\le1\). No analogous sign control has been established here for arbitrary smooth obstacle shapes.
