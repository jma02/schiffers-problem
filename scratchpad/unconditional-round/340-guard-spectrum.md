# A full-list bound from the spectrum between the true obstacle and a circle

Let a planar sound-soft obstacle \(D\) with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) wall fit in \(B_R\). Write \(L(k,d)\) for the number of obstacles in this class matching its full complex far field for the prescribed plane at wavenumber \(k>0\) and direction \(d\). Rivals can have any size and any number of material components. Put \(A=\max(1,kR)\). Impose a Dirichlet condition on the true wall and on an artificial concentric circle of radius \(\rho>5A/k\). With the ordinary Dirichlet Laplacian on the intervening fluid, set
\[
 \delta_\rho=\min\!\left(1,\frac{\operatorname{dist}(k^2,\sigma(-\Delta^D_{B_\rho\setminus D}))}{k^2}\right).
\]
For an absolute constant \(C\), every choice of direction satisfies
\[
 \log_2 L(k,d)\le C\min\{A^2,\ A+\log(1/\delta_\rho)\}^{5/2}.                 \tag{1}
\]
At \(\delta_\rho=0\) use the first term. One can use the most favorable of several circles. In particular a gap of at least \(e^{-\gamma A}\) at just one circle gives \(C_\gamma A^{5/2}\). A sequence with \(\log_2 L\ge c A^5\) and \(A\to\infty\) would force an eigenvalue within \(k^2e^{-c' A^2}\) of \(k^2\) for **every** such circle. The constants are uniform over the true geometry.

The test uses just one physical wave. The artificial spectrum can be checked for a proposed generator independently of the measured direction. It detects a necessary feature of a large list. A single eigenfrequency of the artificial disk problem can occur even when the physical obstacle is unique.

## A field with large angular orders is almost trapped

Scale to \(k=1\), write \(p=e^{ix\cdot d}\), and expand \(w=U_D-p=\sum_{j\in\mathbb Z} b_j H^{(1)}_{|j|}(r)e^{ij\theta}\) beyond \(B_A\). The unrestricted coefficient theorem already gives \(\sum|b_j|^2\le C A^2\). We establish a stronger tail at a frequency with a positive guard gap \(\delta=\delta_\rho\). [Physical coefficient theorem](191-all-size-planar-list.md)

We need two estimates on the annuli \(I=[3A/2,2A]\) and \(O=[4A,5A]\). With \(H_j=H^{(1)}_j\), for \(j\ge C_0 A\), \(r_i\in I\), \(r_o\in O\), they are
\[
 |H_j(r_i)|\ge (j/(C A))^j,\qquad
 |H_j(r_o)|+|H'_j(r_o)|\le C e^{-c j}|H_j(r_i)|.                         \tag{2}
\]
Here and below constants may be enlarged independent of \(D,A,j\). Nicholson's formula expresses the squared modulus as
\[
 |H_j(r)|^2=\frac8{\pi^2}\int_0^\infty K_0(2r\sinh t)\cosh(2jt)\,dt .
\]
For the lower bound restrict \(t\) to a fixed small interval beginning at \(\log(j/(4A))\). There \(2r_i\sinh t\le Cj\); the positive integral \(K_0(v)=\int_0^\infty e^{-v\cosh s}\,ds\) gives \(K_0(v)\ge c e^{-Cv}\) for \(v\ge1\). Taking a square root proves the first estimate. In the integral at \(r_o\), for \(t\ge1/2\) set \(\sinh t'=(r_o/r_i)\sinh t\). The increment \(t'-t\) has an absolute positive lower bound, and \(dt/dt'\le1\). The new integrand is at most \(Ce^{-c j}\) times the one at \(r_i\). For \(t<1/2\) the contribution is bounded by \(C e^j\), since \(r_o\ge4\) and \(K_0(8\sinh t)\) is integrable there. Increase \(C_0\) to absorb this contribution by the first inequality in (2). The derivative recurrence and monotonicity of \(|H_j|\) in the integer order give \(|H'_j(r_o)|\le(1+j/r_o)|H_j(r_o)|\); the polynomial factor is absorbed by reducing \(c\). [Nicholson's formula](https://dlmf.nist.gov/10.9.E30) · [Modified Bessel integral](https://dlmf.nist.gov/10.32.E9) · [Derivative recurrence](https://dlmf.nist.gov/10.6)

Take a smooth radial cutoff \(\chi\) equal to one through \(4A\), vanishing from \(5A\) onward, with \(|\nabla\chi|\le C/A\), \(|\Delta\chi|\le C/A^2\). Set \(Y=\|\chi U_D\|_2\). This cutoff field has zero Dirichlet trace and belongs to the operator domain in the guard since its weak Laplacian is in \(L^2\). The spectral theorem bounds \(\delta Y\) by \(\|(-\Delta-1)\chi U_D\|_2\). Only the commutator on \(O\) remains. For \(N\ge C_0 A\), angular orthogonality and (2) bound the part from scattered orders \(|j|>N\) by \(Ce^{-cN}(Y+CA)\). In fact the weighted radial integrals on \(I,O\) have comparable area, \(Y\) controls the total on \(I\), and the incident norm there is \(O(A)\).

For the other orders the ordinary Bessel recurrence and the bounded \(H_0,H_1\) on \(r\ge1\) give \(|H_j(r_o)|+|H'_j(r_o)|\le C(2+2N/A)^{N+1}\) uniformly through order \(N\). The coefficient norm above, the area of \(O\), and the incident contribution then give
\[
 \delta Y\le \exp(CN\log(2+N/A))+Ce^{-cN}(Y+CA).
\]
Choose \(N=\lceil C_1(A+\log(1/\delta))\rceil\). The final \(Y\) term is absorbed, and \(\delta^{-1}\) is absorbed by increasing the constant in the exponent. Thus \(Y\le \exp(CN\log(2+N/A))\).

## From the angular coefficients to a count for the whole list

Project the scattered field on \(I\) onto a single angular order. The first estimate in (2) yields, for \(|j|\ge C_0A\),
\[
 |b_j|\le \exp(CN\log(2+N/A))\frac{(C_2A)^{|j|}}{|j|!}.
\]
Choose \(m=\lceil C_3N\rceil\), with \(C_3\) a sufficiently large absolute constant. Stirling's elementary lower bound on the factorial gives a majorant at \(m+1\) at most \(e^{-m}\), with successive ratios \(C_2A/(j+1)\). These ratios can be made arbitrarily small by fixing \(C_3\). Flux conservation now gives \(\sum|b_j|^2=-\Re\sum\overline{a_j}b_j\) with \(|a_j|=1\), and thus \(\sum|b_j|^2\le C m\) by Cauchy–Schwarz on the central orders and the absolute tail bound.

These are the hypotheses the previous fifth-power count used from the native obstacle. To spell out the dependence, take \(b=1024(m+1)\) as the reporting radius. The small factorial tail and the \(\ell^2\) bound give a zero-free guard of radius \(C m^2\), a stream displacement of order \(m\) beyond \(b\), and \(O(m^2\log(2+m))\) bounded truncated nonzero chambers of the native pressure there. The radial Jensen proof uses the tail with \(C_2A/m\) small also on its complex contours. On the lobes bounded by an actual rival's returning arcs, the vertical flux estimate bounds the total slice length at \(x\ge m^{3/2}\) by \(C(\log(2+m)+m^2/x)^2\). The part closer in has area \(O(m^{5/2})\) and integrating the far slices gives the same bound. All these proofs depend on \(m\) through the support bound \(A\le C m\), the coefficient norm, and the stated factorial majorant. Hence the maximum alternate area of a single rival is \(O(m^{5/2})\). The comparison tree and the native chamber count give \(\log_2 L\le C m^{5/2}\). Taking also the original choice \(m=O(A^2)\) proves (1). [Radial count](193-ray-count.md) · [Stream displacement](202-stream-width.md) · [Lobe estimate with its \(m\)-dependence](238-lobe-list.md) · [From alternate area to list length](234-alternate-pockets.md)

## Locating the exceptional frequencies before specifying a direction

Fix \(D\subset B_R\), a band \(K\le k\le2K\) with \(B=KR\ge1\), and the physical reporting circle of radius \(6R\). For any fixed \(\gamma>0\), draw intervals about the square roots of its fluid Dirichlet eigenvalues in energy range \([0,8K^2]\), each of half-width \(4K e^{-\gamma B}\). Outside their union \(\delta_{6R}\ge e^{-\gamma B}\): if the normalized distance were smaller, then \(|k-\sqrt\lambda|=|k^2-\lambda|/(k+\sqrt\lambda)\le 2K e^{-\gamma B}\) for some eigenvalue in that range. There are \(O(B^2)\) such eigenvalues with multiplicity by extension by zero into the enclosing square and its elementary Dirichlet count. Therefore
\[
 \log_2 L(k,d)\le C_\gamma B^{5/2}
\]
simultaneously for every incident direction outside an exceptional set **in wavenumber** of total length at most \(C K B^2 e^{-\gamma B}\). The interval centers use the chosen true wall. The count, widths and constants are uniform over its shape. The exceptional intervals may include many frequencies at which the same bound or uniqueness actually holds. For example the spatial inversion theorem at \(kR\le2.301\) is pointwise in frequency and obtains a singleton.

At the frequencies inside these intervals (1) still applies, as does the unrestricted \(O(A^5)\) bound. The argument narrows the circumstances under which a large list could occur. A two-member list is compatible with either exponent, so exclusion of the isolated matching pair remains necessary for one-wave uniqueness.
