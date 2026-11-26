# A finite-area sign bound for a buried disk at high frequency

Let \(D\) have smooth Jordan boundary, let \(K\Subset D^\circ\) be a smooth sound-soft rival with connected exterior, and put \(L=D^\circ\setminus K\). Suppose \(B_R(c)\subset L\), with its closure inside \(D^\circ\). Define
\[
                  T=kR,\qquad a=\frac{|L\setminus B_R(c)|}{R^2}.
\]
For \(T\ge2\) the following is a sufficient geometric condition:
\[
                            a\le (100T)^{-32T}.                         \tag{1}
\]
Every real Dirichlet eigenfunction of \(L\) at \(k^2\) has **at most \(2\lfloor T\rfloor\) cyclic sign changes** of its conormal on \(\partial D\). Thus a single plane wave distinguishes \(D\) and \(K\) if one real quadrature of the physical conormal of \(D\) has \(2\lfloor T\rfloor+2\) cyclically alternating, nonzero samples. The constant and exponent in (1) are sufficient bounds. The estimate applies at the actual frequency, including along \(kR\to\infty\), with moving enclosing walls, arbitrarily many passages, and arbitrarily close disk levels. It uses no bound on wall curvature. It counts strict sign alternations on the wall. A conormal zero touching the same sign on both sides contributes no alternation.

For a pocket specified by \(B_{r-\eta}(c)\subset L\), one can take \(R=r-\eta\) and use \(|L\setminus B_r|+\pi(r^2-R^2)\) as an upper bound for the numerator of \(a\). For a fixed positively curved \(D\) with \(\pi r\kappa_{\max}<1\), the illuminated arcs give more than \(2kr\) strict alternations for all directions once \(k\) is sufficiently large. Thus (1) implies one-wave exclusion there at all sufficiently large actual frequencies. The test by physical samples also applies to enclosing walls outside this curvature class. [Illuminated-arc count and the compact-band disk theorem](measured-wall-signs-at-a-hidden-disk-resonance.md)

## The high angular modes are controlled by the fluid area

Translate and scale to the unit disk \(B\), so the scaled wavenumber is \(T\) and the outside fluid has area \(a\). Extend a real Dirichlet eigenfunction \(u\), normalized to \(L^2\) norm one, by zero. Write \(m=\|u\|_{L^2(\mathbb R^2\setminus B)}\), \(g=u|_{\partial B}\), and \(\gamma=\|g\|_{L^2(d\theta)}\). Domination of the Dirichlet heat kernel by the free heat kernel, followed by Cauchy–Schwarz, gives \(\|u\|_\infty\le e^{tT^2}/\sqrt{8\pi t}\). Indeed \(u=e^{tT^2}e^{t\Delta_L}u\), and the free kernel at time \(t\) has \(L^2\) norm \((8\pi t)^{-1/2}\). Taking \(t=1/(2T^2)\) gives \(\|u\|_\infty\le T\). Integrating \(-\partial_\rho(\rho|u|^2)\) from \(1\) to infinity and using \(\|\nabla u\|_2=T\) gives
\[
             m\le T\sqrt a,\qquad \gamma^2\le 2Tm\le2T^2\sqrt a.        \tag{2}
\]
The radial calculation holds for the zero extension by \(H^1\) approximation.

Use complex Fourier coefficients with normalization \(1/(2\pi)\) and put \(M=\lfloor T\rfloor\). Regularity at the center makes the \(n\)-th radial coefficient \(b_n J_{|n|}(T\rho)\). For each integer \(n>T\), \(J_n\) stays positive on \(0<x\le T\) and its logarithmic derivative obeys
\[
             p(x)=xJ'_n(x)/J_n(x)\ \ge\ \sqrt{n^2-x^2}.
\]
Indeed \(p=n-x^2/(2(n+1))+O(x^4)\) begins above the right side. At a first contact the equation \(xp'=n^2-x^2-p^2\) gives \(p'=0\), whereas the derivative of the right side is strictly negative. This also keeps \(J_n\) increasing as long as it is positive and precludes a first zero there. Integration gives
\[
      0<\frac{J_n(Ts)}{J_n(T)}\le
      \exp\!\big[-\log(1/s)\sqrt{n^2-T^2}\big]\qquad(0<s\le1).         \tag{3}
\]
The order \(n\) component for \(|n|>M\) therefore equals \(g_n J_{|n|}(T\rho)/J_{|n|}(T)\). Its boundary value follows by the \(H^1\) trace from the disk, including where the rim touches material. The bound by one in (3), integration in \(\rho\,d\rho\), and Parseval give total squared high-mode mass in \(B\) at most \(\gamma^2/2\). By (1) and (2) the low orders \(|n|\le M\) have \(L^2(B)\) norm at least \(1/2\). This cutoff treats every low angular order at once. [Bessel equation and regular series](https://dlmf.nist.gov/10.2)

## A cut that sees a low mode and suppresses the analytic tail

Take \(s_-=1-1/(2T^2)\), \(s_+=1-1/(4T^2)\). Some \(|n|\le M\) contributes \(L^2(B)\) norm at least \(1/(2\sqrt{2M+1})\). With \(y=J_{|n|}\) its squared radial norm is given by
\[
        \int_0^1 y(T\rho)^2\rho\,d\rho
         =\tfrac12\big[y'(T)^2+(1-n^2/T^2)y(T)^2\big]
         \le \max(|y'(T)|,|y(T)|)^2 .
\]
The identity follows by differentiating \(x^2y'(x)^2+(x^2-n^2)y(x)^2\) and integrating \(2xy(x)^2\). On \(I=[Ts_-,Ts_+]\), of length \(1/(4T)\), the mean-value theorem gives a point with \(|y'|\le8T\sup_I|y|\). The first-order Bessel system for \((y,y')\) has induced maximum-norm matrix bound \(2\) on \([Ts_-,T]\), since \(x\ge7T/8\), \(|n|\le T\), and \(T\ge2\). Gronwall's inequality between that point and \(T\) costs a factor at most \(e^{1/T}<2\). Consequently, on some cut \(s\in[s_-,s_+]\) the selected Fourier coefficient satisfies
\[
            |b_n y(Ts)|\ \ge\
              \frac1{32T\sqrt{2\pi(2M+1)}}\ \ge\ \frac1{128 T^{3/2}}. \tag{4}
\]
Let \(P(z)=\sum_{|n|\le M} b_nJ_{|n|}(Ts)z^n\). Its supremum on the unit circle is at least (4).

Write \(E(z)\) for the sum over \(|n|>M\) at that cut, with \(z=e^{i\theta}\) on the real circle. Set \(\beta=\log(1/s_+)\) and \(\tau=\beta/4\). By (3) and Cauchy–Schwarz,
\[
 \sup_{|\log|z||\le\tau}|E(z)|
 \le \frac{\gamma}{\sqrt{2\pi}}
 \left(\sum_{|n|>M} e^{2|n|\tau-2\beta\sqrt{n^2-T^2}}\right)^{1/2}
 \le 3T^2a^{1/4}.                                                       \tag{5}
\]
In fact \(1/(4T^2)\le\beta\le1/(3T^2)\). For \(M<|n|<2T\) the sum costs at most \(8T\). For \(|n|\ge2T\), use \(\sqrt{n^2-T^2}\ge3|n|/4\) and sum \(e^{-\beta|n|}\) at a cost at most \(2/\beta\le8T^2\). These estimates also give absolute holomorphic convergence in a neighborhood of the closed annulus.

## Two contours count zeros even when the low trace has a multiple zero

Factor \(Q(z)=z^M P(z)\). It is a nonzero polynomial of degree at most \(2M\). Put \(h=\tau/[8(2M+1)]\). There exist \(t_+\in[\tau/2,\tau]\) and \(t_-\in[-\tau,-\tau/2]\) at distance at least \(h\) from the logarithmic moduli of every nonzero root of \(Q\). The excluded intervals have total length at most \(4Mh<\tau/2\). On either circle \(|z|=e^{t_\pm}\), for each root \(w\) of \(Q\) one has
\[
   \frac{|z-w|}{1+|w|}\ge \frac{1-e^{-h}}{1+e^\tau}
                       \ge \frac1{2000T^3}.
\]
For nonzero roots this follows by considering \(|w|\le e^{-h}|z|\) and \(|w|\ge e^h|z|\), using \(e^{-\tau}\le |z|\le e^\tau\). A root at zero satisfies the same estimate directly. The numerical bound uses \(h\ge1/(320T^3)\), \(1-e^{-h}\ge h/2\) and \(1+e^\tau<3\). On the unit circle each corresponding factor has modulus at most \(1+|w|\). Comparing the products and dividing by \(z^M\) gives, on both contours,
\[
      |P(z)|\ \ge\ e^{-M\tau}(2000T^3)^{-2M}\sup_{|\zeta|=1}|P(\zeta)|
               \ \ge\ \frac{(2000T^3)^{-2T}}{256T^{3/2}}.             \tag{6}
\]
Under (1) this exceeds (5), since
\((100T)^{8T}/(2000T^3)^{2T}=(2.5\cdot10^9 T^2)^T>768T^{7/2}\).
Thus \(P+tE\), \(0\le t\le1\), stays nonzero on both contours and preserves the winding number on each. The argument principle on the annulus between them gives the same number of zeros for \(P+E\) and \(P\), counted with multiplicity, at most \(2M\). In particular the real inner trace \(u(s,\theta)\) has at most \(2M\) zeros. For a physical phase \(\alpha\) this argument is applied to the Fourier coefficients of the real field \(\Re(e^{-i\alpha}U)\) itself. On the unit circle opposite coefficients are conjugates. The Laurent series continues that same real trace to the annulus. All estimates are uniform in \(\alpha\) after positive real normalization.

## Transferring sign alternations to the measured wall

In the scaled coordinates the remainder \(L\setminus\overline{B_s}\) has area at most \(a+\pi/T^2\). Since (1) gives \(T^2a<1\), the planar Faber–Krahn inequality gives its first Dirichlet eigenvalue at least \(\pi j_{0,1}^2/(a+\pi/T^2)>T^2\). Every sign domain in the remainder entered at a nonzero wall conormal must therefore reach a nonzero interval of the same interior sign on \(\partial B_s\). Otherwise its signed restriction, extended by zero, gives a Dirichlet test of Rayleigh quotient \(T^2\) on the remainder. This test follows by truncating the signed restriction at positive levels and passing to the limit.

Each strict alternating list of wall conormals enters alternating sign regions along short inward segments, with one common reversal of sign. Within each such region join its entrances to an accessible inner interval by an embedded tree, and run disjoint paths in a small neighborhood of that tree to distinct target points. Regions are disjoint and their target intervals may be chosen disjoint. The resulting arcs span the annulus between \(\partial D\) and \(\partial B_s\), so their endpoint lists have the same cyclic order up to reversal. An alternating list of length \(N\) on the wall therefore forces at least \(N\) distinct zeros on the inner circle. The contour estimate gives \(N\le2M\). [Detailed construction of the disjoint arcs](sign-changes-from-a-pocket-to-the-measured-wall.md)

At equality of full complex far fields for one traveling wave, exterior uniqueness identifies the total fields outside \(D\). The native total for \(K\) vanishes on both walls of \(L\), so each of its real quadratures restricts to a real Dirichlet eigenfunction there. The outer conormal is the corresponding physical quadrature of the enclosing field. A strict sample already guarantees the chosen quadrature is nonzero. The same positive normalization used in (2) preserves all its sample signs, proving the stated one-wave test.
