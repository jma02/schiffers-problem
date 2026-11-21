# A sharp, diameter-free approximation to the full physical column

In three dimensions let \(q_d\) be the physical soft charge for \(I_d=e^{ikd\cdot x}\). Use \(\mu,C,a,\kappa=ka\) and the explicit bounds \(A,b\) from [the charge estimate](soft-physical-charge-balayage.md). Write \(F(\omega,d)\) for the outgoing coefficient normalized by \(u^s=e^{ikr}F/r+O(r^{-2})\) and \(\widehat\mu(\xi)=\int e^{-i\xi\cdot x}\,d\mu(x)\). Then

\[
 \sup_{d,\omega}\frac{|4\pi F(\omega,d)+\widehat\mu(k(\omega-d))|}{C}
 \le D(\kappa,t):=e^\kappa-1+b\frac{1+A}{1-b}
 \qquad (b<1).
\]

Choosing \(t=\kappa\downarrow0\) makes the right side \(2\kappa+O(\kappa^2\log(1/\kappa))\), with absolute constants. In particular a single complex forward datum estimates the capacitary radius:

\[
 |F(d,d)+a|/a\le2\kappa+O(\kappa^2\log(1/\kappa)).
\]

Every direction and every smooth solid have the same bound, including solids whose electrical diameter tends to infinity. The order \(\kappa\) of the complex forward error cannot be decreased uniformly.

## 1. An energy estimate that measures changes of phase

For a wall trace \(f\), write \(v_f\) for its two-sided harmonic lift, decaying in the exterior. Its charge is \(\sigma_f\). The sesquilinear energy \(E(f,g)=\int \nabla\bar v_f\cdot\nabla v_g=\int\bar f\,d\sigma_g\) satisfies

\[
 E(f,f)\ge\int |f|^2\,d\mu .
\]

Indeed \(p=N*\mu\) is the two-sided harmonic lift of 1. Expanding the gradient of \(v_f=p(v_f/p)\) and integrating by parts gives

\[
 E(f,f)-\int|f|^2d\mu=\int p^2 |\nabla(v_f/p)|^2 .
\]

The sphere term at infinity tends to zero since \(v_f=O(r^{-1})\), \(p\sim a/r\) and \(\partial_r p=O(r^{-2})\). The same identity holds for pairs by polarization. Therefore the energy defect is a positive semidefinite Hermitian form.

Let \(V\) be the decaying, two-sided Yukawa lift of 1 at screening mass \(k\), with positive boundary charge \(\rho=(-\Delta+k^2)V\). Positivity follows from the maximum principle and the signs of its two wall derivatives. In fact \(V\le p\) on both sides by comparison, with equality of their traces, so \(\rho\ge\mu\). Set \(Y_k=e^{-k|x|}N\). On \(\partial K\), Jensen gives \(Y_k*\mu\ge e^{-\kappa}\): under the probability measure \(N(x-y)d\mu(y)\) the mean distance \(|x-y|\) is \(a\), since \(p(x)=1\). Testing against \(\rho\) and using \(Y_k*\rho=V=1\) on \(\partial K\) gives \(\rho(\partial K)\le e^\kappa C\).

The trace \(I_d\) admits the trial extension \(I_d V\). Its energy is \(\int(|\nabla V|^2+k^2 V^2)=\rho(\partial K)\). The harmonic lift minimizes Dirichlet energy, whence

\[
 0\le E(I_d,I_d)-C\le (e^\kappa-1)C .
\]

Cauchy–Schwarz for the defect form shows that \(|E(I_\omega,I_d)-\int\bar I_\omega I_d\,d\mu|\le(e^\kappa-1)C\).

## 2. The scattering correction

The actual charge obeys \(\|q_d-\sigma_{I_d}\|_{\rm TV}\le b\|q_d\|_{\rm TV}\le b(1+A)C/(1-b)\) by the two-sided sweep. Test the difference against \(\bar I_\omega\), recalling \(-4\pi F(\omega,d)=\int\bar I_\omega dq_d\). Adding the static bound proves the result. At \(t=\kappa\), \(A=O(\kappa\log(1/\kappa))\) and \(b=\kappa+O(\kappa^2\log(1/\kappa))\).

The same \(D(\kappa,t)\) controls in total variation the **in-phase wall charge**:

\[
 \|\Re(\bar I_d q_d)-\mu\|_{\rm TV}\le D(\kappa,t) C .
\]

To see the static sign pointwise, \(|v_{I_d}|\le p\) by the maximum principle, with equality on the wall. The difference of their interior normal derivatives and the negative difference of their exterior normal derivatives both have the signs that give \(\Re(\bar I_d\sigma_{I_d})\ge\mu\); here \(\partial_\nu|v_{I_d}|=\Re(\bar I_d\partial_\nu v_{I_d})\) on the wall. Consequently the static total variation of the difference is exactly \(E(I_d,I_d)-C\).

For a ball of radius \(a\), the forward optical theorem gives \(\operatorname{Im}F(d,d)=ka^2(1+O(\kappa))\) since its leading real far field is \(-a\), uniformly in angle. This also follows from the spherical monopole series. As \(\widehat\mu(0)=C\) is real, any uniform \(o(\kappa)\) complex forward bound is impossible.

**What worked.** The positive defect in the Newtonian trace energy tests *all* observable plane traces at once. It removes the logarithm from the full angular data estimate and from the total variation of the in-phase charge. **Where it stops.** The bound for the entire complex wall charge in total variation still contains a logarithm when electrical diameter is unrestricted. A determination of the total capacity from an observed forward value uses the small-capacity regime as a prior; this asymptotic alone does not classify high-capacity candidates.
