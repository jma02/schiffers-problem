# How far a closed zero curve can move sideways

Let a planar sound-soft obstacle with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls lie in a disk of radius \(R_0\). For its full complex far field at one prescribed incident plane wave, let \(H_F\) be the complement of the unbounded nonzero chamber. Then
\[
              k^2 |H_F|\le C A^{38/7},\qquad A=\max(1,kR_0).
\]
This estimates the entire hidden area, including material and chambers that need not occur in any comparison with a distinct candidate. It also bounds the logarithm of the list by the chamber-area argument. A sharper count of the list can use just the part of one actual rival where the continuation changes. [Alternate pockets](234-alternate-pockets.md) · [Transverse flux](238-transverse-flux.md)

Scale \(k=1\), take the incident wave \(e^{ix}\), and write the native total as \(U=e^{ix}+w\). Put \(m=64\lceil(64A)^2\rceil\), let \(r=\sqrt{x^2+y^2}\), and take \(m\) large. All native zeros outside the disk are inside \(r<Bm^2\), with an absolute \(B\). We write \(C\) for absolute constants that may change. The known sixth-power estimate covers bounded \(m\).

## Follow the zero curve to its point of greatest radius

A nonisolated common zero of the two pressure quadratures at radius \(r>4(m+1)\) satisfies
\[
                       |y|\le C(m+m^2/\sqrt r).                     \tag{1}
\]
Take its connected component in the compact common zero set restricted to \(r\ge4(m+1)\). This set is locally semianalytic, including at the artificial circle. Equivalently, outside the native disk, the nodal set of a nonzero real quadrature consists locally of finitely many analytic branches with distinct tangents. The other quadrature vanishes identically on each shared branch and has only isolated zeros on any remaining branch. Intersecting with the circle inequality preserves this local description. Thus the connected component consists of paths along which the native stream \(\Psi\) is constant, since the current vanishes at every zero. The stream displacement bound \(|\Psi-y-c_\infty|\le Cm\) shows that the transverse coordinates of any two points of this component differ by at most \(Cm\). If it hits the artificial circle we are done. [Stream displacement](202-stream-width.md)

Otherwise choose its point of greatest radius \(r_p\). If a real quadrature has a nonzero gradient there, the local common zero curve must follow its unique regular nodal line, on both sides by analyticity. The line is tangent to the circle of radius \(r_p\), giving \(U_\theta=0\) there. If both gradients vanish the identity still holds. Since \(|\partial_\theta e^{ix}|=|y|\),
\[
                |y_p|\le |w_\theta(r_p,\theta_p)|
                              \le C m^2/\sqrt{r_p}.
\]
For the last inequality the orders through \(m\) have total absolute coefficients \(O(m)\) and Hankel amplitudes \(O(1/\sqrt{r_p})\). The differentiated higher orders have a geometric majorant with the same bound after summation. Since \(r_p\ge r\), this proves (1). The exterior of the band (1) at large \(r\) connects to infinity by moving farther from the axis, with detours past isolated zeros. Consequently (1) also bounds all hidden interior points there, with a possible enlargement of \(C\). [Coefficient and tail bounds](191-all-size-planar-list.md) · [Angular derivatives](192-logarithmic-area.md)

Put \(\eta=m^{-2/7}\), \(R=m^2\eta\). There are no nonisolated zeros at \(x\le-R\) for sufficiently large \(m\). Indeed throughout \(x\le-R/2\) any such zero lies in \(|y|=O(m\eta^{-1/2})=o(R)\) by (1). At and near it use \(W=e^{-ir}w\). On this annulus, allowing a fixed enlargement of \(B\) for the windows below,
\[
               |W_r|\le Cm^{-2}(1+\eta^{-7/2}),\qquad
               |W_\theta|/r\le Cm^{-1}\eta^{-3/2}.
\]
Both bounds tend to zero. At a zero \(|W|=1\), and the phase \(r-x+\arg W\) has \(x\)-derivative \(-2+o(1)\) and \(y\)-derivative \(o(1)\). Every common zero branch here is a smooth graph \(x=x(y)\) with \(|dx/dy|<1\). A nontrivial compact common zero component lying wholly in \(x<-R/2\) is impossible: it would have a point of maximum \(y\), whereas its branch continues on both sides of that height. A component reaching \(x=-R\) from \(x\ge -R/2\) has a branch crossing this slab. On that crossing \(y\) is monotone and its variation is \(O(m)\) by constancy of the stream. This cannot cover an \(x\)-distance \(R/2\). The artificial circle is outside the slab. This also excludes a hidden interior behind \(x=-R\), since only isolated zeros can interrupt a path backward to infinity. In particular all bounded native chambers in \(x<R\) lie in \(r<2R\), by (1).

## Counting and measuring vertical intervals

Fix \(R\le x\le Bm^2\), let \(s=\min(1,x/m^2)\), and put \(K=C_1(\log m+1/s)\). All hidden intervals lie in \(|y|\le Y=C_2m/\sqrt s\) by (1). For each vertical component interval \(I\) of a room, the native current has zero integrated horizontal component. The stream displacement bound on this line consequently gives \(|I|\le C_3m\). With \(V=e^{-ix}U\) the same identity reads \(\|V\|_{L^2(I)}\le\|V_x\|_{L^2(I)}\). These statements hold on each room interval individually. [Interval current identity](238-transverse-flux.md)

On any real window of length \(C_4m\) centered in the band, for fixed \(C_4\), the function \(h=1-|w|^2\) has \(O(K)\) real zeros, with multiplicity. Its sublevel estimate on the window is
\[
              |\{y: |h|\le\epsilon\}|
                     \le Cm\exp[-c\log(1/\epsilon)/K].             \tag{2}
\]
Here and below take \(C_4\) large enough that every interval of a room fits in one such window centered at its midpoint. For a real center \(y_0\), first find a starting point of modulus \(|w|\le1/2\) at distance \(O(m)\). Freeze the radius at \(r_0=\sqrt{x^2+y_0^2}\) and vary the angle as \(\theta=\arctan(y/x)\) over a real interval of length \(C_5m\) about \(y_0\). Parseval gives \(\int |w(r_0,\theta)|^2dy\le Cm\), since \(dy/d\theta\le Cx\) and \(r_0\asymp x\). For fixed large \(C_5\) one value is at most \(1/4\) in modulus. Moving radially to the Cartesian line changes \(r\) by at most \(Cs^{-3/2}\), and changes the dephased \(W\) by at most \(Cm^{-2}s^{-5}=o(1)\). Thus \(|h|\ge3/4\) at a real point within \(C_5m\).

On any fixed larger complex window \(|u-y_0|\le C_6m\) at real abscissa \(x\), the analytic extension of \(h\) satisfies \(\log^+|h|\le K\) after fixing \(C_1\). Indeed form the product of the outgoing expansion and its conjugate continued with incoming Hankel functions. The factors \(e^{ir}\) and \(e^{-ir}\) cancel exactly. Each normalized Hankel function has logarithmic bound \(C(1+n^2)/x+O(1)\) through orders \(m+1\), and \(m|\Im\theta|\le Cm^2/x\). Higher orders sum by the factorial-times-Hankel recurrence since \(|\Im\theta|=o(1)\). The remaining factors contribute at most \(C\log m\). Jensen at the starting point and the one-variable Blaschke/sublevel estimate prove the two assertions, taking \(C_6\) large relative to the real window. Covering the band by \(O(s^{-1/2})\) such windows bounds the number of room intervals by \(C s^{-1/2}K\), since their distinct left endpoints have \(U=0\), hence \(h=0\). [Normalized Hankel bound](193-ray-count.md) · [Sublevel estimate](226-modulus-area.md)

Each interval has length at most \(C K^2\). To see this put \(\rho=m\sqrt{s}\). At any real center \(y_c\) in the band the physical envelope satisfies
\[
        |V(z,u)|\le e^{CK},\qquad |z-x|\le cxs,\quad
                                            |u-y_c|\le 8\rho.      \tag{3}
\]
Here \(c>0\) is small and fixed. Use the branches \(r=z\sqrt{1+(u/z)^2}\) and \(\theta=\arctan(u/z)\). Their real parts and derivatives give \(\Re r\ge x/2\) and
\[
  |\Im(r-z)|\le C\big(\rho Y/x+(xs)Y^2/x^2\big)\le C/s,\qquad
  m|\Im\theta|\le Cm\big(\rho/x+(xs)Y/x^2\big)\le C/s .
\]
These follow by varying the imaginary parts from zero, using \(|u|\le CY\), \(|z|\asymp x\), \(\partial_u r=u/r\) and \(|\partial_z(r-z)|\le C(Y/x)^2\). In the outgoing field factor \(e^{i(r-z)}\), then apply the same normalized estimates and geometric tail as above. This proves (3).

Choose \(D\) a sufficiently large absolute constant for (2). The exact equation \(\partial_x(2i+\partial_x)V=-\partial_y^2 V\) and the Taylor expansion of the inverse of \(t\mapsto t(2i+t)\) give
\[
         V_x=\sum_{j=1}^{J-1}c_j(-\partial_y^2)^j V+E,
        \qquad |c_j|\le C^j,\quad |E|\le m^{-4DK}.
\]
Use \(J=\lceil C_7 K\rceil\). The residual is a polynomial in \(\partial_x\) of orders \(J\) through \(2J\) with coefficient sum at most \(C^J\). Cauchy on the longitudinal disk in (3) bounds it by \(e^{CK}C^J(2J/(cxs))^J\). Here \(xs\ge m^{10/7}\) and \(K=O(m^{2/7}+\log m)\). Taking \(C_7\) large proves the displayed error. [Finite differential inversion](238-transverse-flux.md)

If \(|I|\ge 2B_0 n^2\), with \(n=\lceil C_8 K\rceil\), split it into equal subintervals of lengths \(B_0 n^2\le l\le2B_0n^2\). Take \(C_8\) sufficiently large after \(C_7,D\), then fix \(B_0\) large. For large \(m\), \(\rho\ge m^{6/7}\) and \(l=O(m^{4/7}+\log^2m)\), so \(2l/\rho\le m^{-1/5}\). On each subinterval use the degree-\(n\) Taylor polynomial of \(V\) centered there. On its complex disk of radius \(2l\) the error is at most \(2e^{CK}(2l/\rho)^{n+1}\). Differentiating on smaller disks costs at most \(h!/l^h\le1\) through \(h=2J\). Thus after summing the errors in the differential inversion they are bounded by \(m^{-4DK}\) pointwise. The polynomial satisfies \(\|P^{(h)}\|_2\le(Cn^2/l)^h\|P\|_2\) on the subinterval, by the Legendre polynomial proof of the interval Markov inequality. With \(B_0\) large the sum of all its derivative terms in that inversion has norm at most \(\|P\|_2/4\). Sum the squared local norm estimates over the partition, or use the triangle inequality for their vector of norms. This gives
\[
        \|V_x\|_{L^2(I)}
                 \le \tfrac14\|V\|_{L^2(I)}+C m^{-4DK}\sqrt{|I|}.
\]
A zero-flux identity on the shorter subintervals is unnecessary: apply it once on \(I\). At least half of \(I\) must have \(|U|\le m^{-2DK}\), hence \(|h|\le3m^{-2DK}\). Since \(I\) lies in a single window of length \(C_4m\), (2) bounds the length of that sublevel set by \(o(1)\). This contradicts the assumed length and proves \(|I|\le C K^2\). [Polynomial norm bound](238-lobe-list.md)

The far hidden area is therefore at most
\[
       C m^2\int_\eta^{B}
               \min(1,t)^{-1/2}\big(\log m+1/\min(1,t)\big)^3\,dt
          \le C m^2\big(\log^3 m+\eta^{-5/2}\big).
\]
On the inner part use the clipped horizontal current test \(\chi(r)\min(x,R)\) from the transverse-flux note. The inner transition at \(r\asymp m\) costs \(O(m^2)\). The preceding backward and transverse bounds place the hidden part with \(x<R\) in \(r<2R\). Its scattered mass and gradient cost \(O(mR)\), so expansion around the unit incident current gives inner area \(O(mR)\). At \(\eta=m^{-2/7}\) both contributions are \(O(m^{19/7})\). Rescaling proves the claimed bound. It leaves room for a second obstacle at a fixed incidence.
