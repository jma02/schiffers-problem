# Independent audit of the all-focal real-layer positivity estimate

Let a real or complex compact \(H^{-1}\) charge \(\mu\) be supported in the confocal \(\overline E_s\) with \(1<s<2\). Let \(v\) be the real Newtonian condenser potential for \(E_s\) relative to \(E_2\), with energy \(C\) in the convention \(N=1/(4\pi|x|)\). Write \(\mathcal E=\langle\mu,N*\mu\rangle\) and \(R=2f\). The confocal flux yields
\[
 C=\frac{4\pi f}{\int_s^2d\xi/(\xi^2-1)}
   =\frac{8\pi f}{\log[(s+1)/(3(s-1))]}.
\]
On the support of \(\mu\), \(v=1\) in the energy trace sense. Fourier duality and \(\lambda_1(E_2)\ge(\pi/R)^2\) then give, for \(H_\omega(t)=|\widehat\mu(kt\omega)|^2\),
\[
 H_\omega(t)\le\mathcal E\,C\,[1+(ktR/\pi)^2].
\]
For \(0\le t\le2\), the derivative costs at most \(2kR\mathcal E\,C[1+(2kR/\pi)^2]\). For the differentiated plane factor use
\[
 \int|\nabla[(\omega\cdot x)v]|^2=\int(\omega\cdot x)^2|\nabla v|^2.
\]
The cross term integrates to \(-\int v^2\) for the compact zero extension, exactly canceling the remaining positive term. Multiplication by the unit complex exponential adds the squared phase term with no cross term because \(v\) is real.

With the standard unnormalized Fourier transform, the difference between the real Helmholtz-layer and Newton energies is
\[
 \frac{k}{(2\pi)^3}\int_{S^2}\operatorname{PV}
       \int_0^\infty\frac{H_\omega(t)}{t^2-1}\,dt\,d\omega .
\]
The tail beyond \(2\) is nonnegative. The principal value of the constant on \([0,2]\) is \(-\tfrac12\log3\). The absolute error from subtracting \(H_\omega(1)\) is at most \(\|H_\omega'\|_\infty\int_0^2(1+t)^{-1}dt=\|H_\omega'\|_\infty\log3\). Hence the proposed bound on the real layer is
\[
 \mathcal E_k\ge (1-CB)\mathcal E,\qquad
 B=\frac{k\log3}{2\pi^2}
    \left[\tfrac12(1+(kR/\pi)^2)+2kR(1+(2kR/\pi)^2)\right].
\]
For numerical optimization replace \(2\) by any \(T>1\), replacing the two logarithmic factors by \(\tfrac12\log[(T+1)/(T-1)]\) and \(\log(1+T)\), respectively. The derivative bound then uses \(\max(1,T)=T\).

**What worked.** The sign of the high-frequency tail avoids estimating any Fourier cutoff or fourth derivative. At fixed \(k,f\), reducing \(s\) explicitly enforces \(CB<1\) and the independent transverse slab condition \(kf\sqrt{s^2-1}<\pi/2\). This supplies a usable reference for the Wronskian and \(\ell^1\) waist tests at any focal length.

**What still requires separate input.** If the support is proposed rather than known to carry the measured column, this positive-layer estimate is applied conditionally to a hypothetical source there. The conclusion about realizable soft obstacles uses the Dirichlet energy budget. Positivity of a free-space layer on the guard by itself has no data dependence.
